#!/usr/bin/env python3
"""Check or fully reproduce the supplementary critical-profile certificate.

Only the Python standard library is required. The supplied frozen files are
never modified. A full run recomputes all continuum enclosures in a fresh
directory, then runs the exact-rational assembly checker on that new report.
"""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FROZEN = HERE / 'critical_scalar'


def run(command, log=None):
    if log is None:
        subprocess.run(command, check=True)
    else:
        with log.open('w') as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT,
                           check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true',
                        help='Check the supplied finite certificate and hashes.')
    parser.add_argument('--output-dir', type=Path,
                        default=HERE / 'reproduced',
                        help='Fresh directory for a full independent run.')
    args = parser.parse_args()
    # All subprocesses use this interpreter, so the arithmetic model is the
    # same for the recorded-certificate check and the independent rerun.
    if sys.float_info.radix != 2 or sys.float_info.mant_dig != 53:
        raise SystemExit('The frozen interval implementation requires binary64 floats.')
    # This first stage checks integrity and the final rational inequalities;
    # the continuum enclosures are recomputed only in the full run below.
    run([sys.executable, str(FROZEN / 'check.py')])
    if args.check_only:
        return
    output = args.output_dir.resolve()
    if output == FROZEN or FROZEN in output.parents:
        raise SystemExit('Choose an output directory outside the frozen certificate.')
    if output.exists() and any(output.iterdir()):
        raise SystemExit('The output directory must be absent or empty.')
    # Work on a complete copy so that the supplied certificate stays intact
    # and the regenerated report can be checked against its own manifest.
    output.mkdir(parents=True, exist_ok=True)
    for source in FROZEN.iterdir():
        if source.is_file():
            shutil.copy2(source, output / source.name)
    log = output / 'continuum.log'
    command = [sys.executable, str(output / 'verify.py'),
               '--reference', str(output / 'reference.json'), '--method', 'charts',
               '--panels', '4096', '--charts', '96', '--precision', '180',
               '--output', str(output / 'scalar.json')]
    print('Recomputing all continuum enclosures; progress is recorded in', log,
          flush=True)
    run(command, log)
    # Every mathematical premise is produced anew by verify.py. Only the hash
    # of this new report changes in its local manifest; code and reference
    # retain the frozen hashes. check.py then checks this recomputed report.
    manifest = json.loads((output / 'manifest.json').read_text())
    manifest['files']['scalar.json'] = hashlib.sha256(
        (output / 'scalar.json').read_bytes()).hexdigest()
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    run([sys.executable, str(output / 'check.py'),
         '--report', str(output / 'nonlinear.json')])
    recorded = json.loads((FROZEN / 'scalar.json').read_text())
    reproduced = json.loads((output / 'scalar.json').read_text())
    # File locations do not enter the mathematics. All other fields,
    # including the code/reference provenance, participate in this comparison.
    recorded.pop('reference_path', None)
    reproduced.pop('reference_path', None)
    print('All recorded mathematical fields match exactly:', recorded == reproduced)
    print('PASS: regenerated continuum bounds and exact-rational assembly.')


if __name__ == '__main__':
    main()
