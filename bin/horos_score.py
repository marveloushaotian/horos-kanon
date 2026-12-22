#!/usr/bin/env python3
"""Score one sample's feature table with the frozen Horos model.

Every record gets the model's plasmid score, its length bin, the strictest
preset whose per-bin threshold the score reaches (conservative, default,
relaxed; nested) or none, and a chromosome flag: 1 when the score is below the
length bin's chromosome cutoff.

The thresholds are precision targets measured on held-out subjects, so they are
part of the method: changing one changes what the preset means, not how strict
it is. The model directory is checked against its manifest before anything is
scored -- a model file that is not the one the thresholds were measured on would
give scores the presets do not describe.

Missing feature values are NaN, as they were in training, and the matrix is
float32, as it was in training: a sample that is in no group-level step is
scored with those columns missing rather than with zeros.
"""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import xgboost

BINS = ((1000, 2000, '1-2 kb'), (2000, 5000, '2-5 kb'), (5000, 10000, '5-10 kb'), (10000, float('inf'), '>=10 kb'))
PRESETS = ('conservative', 'default', 'relaxed')
MODEL_NAME = {'linear': 'linear', 'circles': 'circle'}
RECORD_KEY = {'linear': 'contig', 'circles': 'circle_id'}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--kind', required=True, choices=sorted(MODEL_NAME))
    p.add_argument('--model-dir', type=Path, required=True)
    p.add_argument('--features', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--manifest-sha256', help='the manifest digest this run expects')
    return p.parse_args()


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def check_model_dir(directory, expected_manifest):
    """Every file the manifest lists must be the file it lists."""
    manifest_path = directory / 'manifest.json'
    if not manifest_path.exists():
        raise SystemExit(f'{directory} has no manifest.json: it is not a Horos model directory')
    if expected_manifest and digest(manifest_path) != expected_manifest:
        raise SystemExit('The model manifest is not the one this run expects')
    manifest = json.loads(manifest_path.read_text())
    for name, want in manifest.get('files', {}).items():
        path = directory / name
        if not path.exists():
            raise SystemExit(f'The model directory is missing {name}')
        got = digest(path)
        if got != want:
            raise SystemExit(f'{name} is not the file the manifest lists ({got[:12]} != {want[:12]})')
    return manifest


def read_table(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)


def length_bin(length):
    for low, high, name in BINS:
        if low <= length < high:
            return name
    return None


def read_thresholds(path):
    thresholds = {}
    with path.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            thresholds[(row['length_bin'], row['preset'])] = float(row['threshold'])
    return thresholds


def read_cutoffs(path, kind):
    cutoffs = {}
    with path.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['records'] == kind:
                cutoffs[row['length_bin']] = float(row['chromosome_below'])
    return cutoffs


def main():
    a = parse_args()
    check_model_dir(a.model_dir, a.manifest_sha256)
    model_name = MODEL_NAME[a.kind]
    features = (a.model_dir / f'{model_name}_features.txt').read_text().split()
    thresholds = read_thresholds(a.model_dir / f'{model_name}_thresholds.tsv')
    cutoffs = read_cutoffs(a.model_dir / 'chromosome_cutoffs.tsv',
                           'linear' if a.kind == 'linear' else 'circles')

    booster = xgboost.Booster()
    booster.load_model(str(a.model_dir / f'{model_name}_model.json'))

    fieldnames, rows = read_table(a.features)
    key = RECORD_KEY[a.kind]
    if rows and key not in fieldnames:
        raise SystemExit(f'The feature table has no {key} column')
    missing = [name for name in features if name not in (fieldnames or [])]
    if missing and rows:
        raise SystemExit(f'The feature table lacks {len(missing)} of the model\'s features: '
                         + ', '.join(missing[:5]))

    if rows:
        matrix = np.full((len(rows), len(features)), np.nan, dtype=np.float32)
        for i, row in enumerate(rows):
            for j, name in enumerate(features):
                value = row.get(name, '')
                if value not in ('', 'NA', 'NaN', 'None'):
                    matrix[i, j] = float(value)
        scores = booster.predict(xgboost.DMatrix(matrix, feature_names=features))
    else:
        scores = []

    with gzip.open(a.output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record', 'length', 'score', 'length_bin', 'preset', 'chromosome'])
        for row, score in zip(rows, scores):
            length = int(float(row['length']))
            name = length_bin(length)
            if name is None:
                # Below the floor: the model was not trained on it and does not score it
                writer.writerow([row[key], length, 'NA', 'NA', 'none', 'NA'])
                continue
            preset = 'none'
            for candidate in PRESETS:
                if score >= thresholds[(name, candidate)]:
                    preset = candidate
                    break
            writer.writerow([
                row[key], length, f'{float(score):.6f}', name, preset,
                '1' if score < cutoffs.get(name, 0.0) else '0',
            ])


if __name__ == '__main__':
    main()
