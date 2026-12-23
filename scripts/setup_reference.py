#!/usr/bin/env python3
#coding: utf-8
'''
Official OptiType 1.3.1 reference setup & binary index builder for fast_optitype.
Downloads unmodified upstream reference files from FRED-2/OptiType (v1.3.1) or extracts
them from a local directory / fred2/optitype Docker image, exports alleles_table.tsv and
alleles_features.tsv locally, and builds dna_index.bin / rna_index.bin.

Usage examples:
    python3 scripts/setup_reference.py --data-dir data
    python3 scripts/setup_reference.py --from-dir /path/to/OptiType/data --data-dir data
    python3 scripts/setup_reference.py --from-docker fred2/optitype --data-dir data

Environment (versions)
    - python: 3.8+ (stdlib; optional h5py or tables+pandas for direct alleles.h5 export)
    - upstream reference: FRED-2/OptiType v1.3.1 (BSD-3-Clause; IPD-IMGT/HLA CC BY-ND 4.0)
'''

import argparse
import os
import pickle
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent

params = {
    # Output directory where reference FASTAs, TSVs, and binary indices will be created
    'data_dir': str(ROOT_DIR / 'data')
    # Upstream OptiType 1.3.1 raw data base URL
    , 'base_url': 'https://raw.githubusercontent.com/FRED-2/OptiType/v1.3.1/data'
    # Optional local OptiType 1.3.1 data directory (offline mode)
    , 'from_dir': None
    # Optional local Docker image containing OptiType 1.3.1 (e.g. fred2/optitype)
    , 'from_docker': None
    # Path to build_index C++ binary
    , 'build_index_bin': str(ROOT_DIR / 'build_index')
    # Keep temporary alleles.h5 after exporting TSV files
    , 'keep_h5': False
}


def decode_cell_v01(val):
    '''
    Purpose: Convert bytes/numpy scalar values from HDF5 into clean UTF-8 strings.
    Input: val (any scalar or bytes).
    Output: str.
    '''
    #1 Decode bytes to UTF-8 and convert numeric/other scalars cleanly.
    if isinstance(val, (bytes, bytearray)):
        return val.decode('utf-8', errors='replace')
    if hasattr(val, 'item'):
        val = val.item()
        if isinstance(val, (bytes, bytearray)):
            return val.decode('utf-8', errors='replace')
    return str(val)

#pdata['sample_cell'] = decode_cell_v01(b'HLA00001')


def download_file_v01(url, dst_path):
    '''
    Purpose: Download an upstream reference file atomically to dst_path.
    Input: url(str), dst_path(Path).
    Output: Path.
    '''
    #1 Stream remote file into a temporary file and atomically rename on completion.
    tmp_path = Path(str(dst_path) + '.part')
    print(f"[setup_reference] Downloading {url} -> {dst_path}", flush=True)
    req = urllib.request.Request(url, headers={'User-Agent': 'fast_optitype/1.0'})
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp_path, 'wb') as out_f:
        shutil.copyfileobj(resp, out_f, length=1 << 20)
    tmp_path.replace(dst_path)
    return dst_path

#pdata['downloaded'] = download_file_v01(params['base_url'] + '/hla_reference_rna.fasta', Path('data/hla_reference_rna.fasta'))


def export_h5_with_h5py_v01(h5_path, table_tsv, features_tsv):
    '''
    Purpose: Export OptiType 1.3.1 alleles.h5 (pandas HDFStore) using h5py + stdlib pickle.
    Input: h5_path(Path), table_tsv(Path), features_tsv(Path).
    Output: bool.
    '''
    #1 Import h5py lazily and inspect table/features groups.
    import h5py
    def load_vlen_pickle(ds):
        raw = ds[0]
        raw_bytes = raw.tobytes() if hasattr(raw, 'tobytes') else bytes(raw)
        return pickle.loads(raw_bytes, encoding='latin1')
    with h5py.File(str(h5_path), 'r') as hf:
        #2 Export table group: axis1=allele IDs, block0_items=columns, block0_values=2D array.
        t_grp = hf['table']
        t_ids = [decode_cell_v01(x) for x in t_grp['axis1'][:]]
        t_cols = [decode_cell_v01(x) for x in t_grp['block0_items'][:]]
        t_vals = load_vlen_pickle(t_grp['block0_values'])
        col_map = {}
        for ci, cname in enumerate(t_cols):
            col_map[cname] = t_vals[ci] if t_vals.shape[0] == len(t_cols) else t_vals[:, ci]
        want_tcols = ['type', '4digit', 'locus', 'flags', 'len_dat', 'len_gen', 'len_nuc', 'full_gen', 'full_nuc']
        with open(table_tsv, 'w', encoding='utf-8') as tf:
            tf.write('id\t' + '\t'.join(want_tcols) + '\n')
            for ri, aid in enumerate(t_ids):
                row_vals = [aid] + [decode_cell_v01(col_map[c][ri]) for c in want_tcols]
                tf.write('\t'.join(row_vals) + '\n')
        #3 Export features group: block0=int64 cols (number,start,end,length), block1=object cols (id,feature).
        f_grp = hf['features']
        f_b0_cols = [decode_cell_v01(x) for x in f_grp['block0_items'][:]]
        f_b0_vals = f_grp['block0_values'][:]
        f_b1_cols = [decode_cell_v01(x) for x in f_grp['block1_items'][:]]
        f_b1_vals = load_vlen_pickle(f_grp['block1_values'])
        f_map = {}
        for ci, cname in enumerate(f_b0_cols):
            f_map[cname] = f_b0_vals[:, ci]
        for ci, cname in enumerate(f_b1_cols):
            f_map[cname] = f_b1_vals[ci] if f_b1_vals.shape[0] == len(f_b1_cols) else f_b1_vals[:, ci]
        want_fcols = ['id', 'feature', 'number', 'start', 'end', 'length']
        nrows = len(f_map['id'])
        with open(features_tsv, 'w', encoding='utf-8') as ff:
            ff.write('\t'.join(want_fcols) + '\n')
            for ri in range(nrows):
                row_vals = [decode_cell_v01(f_map[c][ri]) for c in want_fcols]
                ff.write('\t'.join(row_vals) + '\n')
    return True

#pdata['h5py_exported'] = export_h5_with_h5py_v01(Path('data/alleles.h5'), Path('data/alleles_table.tsv'), Path('data/alleles_features.tsv'))


def export_h5_with_pandas_v01(h5_path, table_tsv, features_tsv):
    '''
    Purpose: Fallback export of OptiType 1.3.1 alleles.h5 via pandas.HDFStore + PyTables.
    Input: h5_path(Path), table_tsv(Path), features_tsv(Path).
    Output: bool.
    '''
    #1 Read table and features DataFrames from HDFStore and write exact TSV schemas.
    import pandas as pd
    with pd.HDFStore(str(h5_path), 'r') as store:
        tdf = store['table']
        fdf = store['features']
    want_tcols = ['type', '4digit', 'locus', 'flags', 'len_dat', 'len_gen', 'len_nuc', 'full_gen', 'full_nuc']
    tdf_out = tdf[want_tcols].copy()
    tdf_out.index.name = 'id'
    tdf_out.to_csv(table_tsv, sep='\t')
    want_fcols = ['id', 'feature', 'number', 'start', 'end', 'length']
    fdf[want_fcols].to_csv(features_tsv, sep='\t', index=False)
    return True

#pdata['pandas_exported'] = export_h5_with_pandas_v01(Path('data/alleles.h5'), Path('data/alleles_table.tsv'), Path('data/alleles_features.tsv'))


def extract_from_docker_v01(image_name, data_dir):
    '''
    Purpose: Extract official OptiType 1.3.1 FASTAs and export TSV metadata directly from a Docker image.
    Input: image_name(str), data_dir(Path).
    Output: bool.
    '''
    #1 Run a read-only container export script using the Python 2 + PyTables runtime inside fred2/optitype.
    py_script = (
        "import shutil, pandas as pd; "
        "src='/usr/local/bin/OptiType/data'; "
        "shutil.copy(src+'/hla_reference_dna.fasta', '/out/hla_reference_dna.fasta'); "
        "shutil.copy(src+'/hla_reference_rna.fasta', '/out/hla_reference_rna.fasta'); "
        "s=pd.HDFStore(src+'/alleles.h5', 'r'); "
        "t=s['table'][['type','4digit','locus','flags','len_dat','len_gen','len_nuc','full_gen','full_nuc']]; "
        "t.index.name='id'; t.to_csv('/out/alleles_table.tsv', sep='\\t'); "
        "f=s['features'][['id','feature','number','start','end','length']]; "
        "f.to_csv('/out/alleles_features.tsv', sep='\\t', index=False); s.close()"
    )
    cmd = [
        'docker', 'run', '--rm',
        '--user', f"{os.getuid()}:{os.getgid()}",
        '--entrypoint', 'python',
        '-v', f"{data_dir.resolve()}:/out",
        image_name, '-c', py_script
    ]
    print(f"[setup_reference] Extracting reference data from Docker image {image_name}...", flush=True)
    res = subprocess.run(cmd, check=False)
    return res.returncode == 0

#pdata['docker_extracted'] = extract_from_docker_v01('fred2/optitype', Path('data'))


def run_build_index_v01(build_index_bin, data_dir):
    '''
    Purpose: Invoke C++ build_index to create dna_index.bin and rna_index.bin.
    Input: build_index_bin(Path), data_dir(Path).
    Output: bool.
    '''
    #1 Execute build_index if available; otherwise instruct user to run make index.
    if not build_index_bin.is_file():
        print(f"[setup_reference] Note: {build_index_bin} not built yet. Run 'make all && make index'.", flush=True)
        return True
    print(f"[setup_reference] Building binary indices in {data_dir}...", flush=True)
    res = subprocess.run([str(build_index_bin.resolve()), str(data_dir)], check=False)
    return res.returncode == 0

#pdata['index_built'] = run_build_index_v01(Path('build_index'), Path('data'))


def main_v01():
    '''
    Purpose: Orchestrate OptiType 1.3.1 reference preparation and binary indexing.
    Input: sys.argv.
    Output: int exit code.
    '''
    #1 Parse CLI options.
    indata = {}
    pdata = {}
    parser = argparse.ArgumentParser(description='Fetch OptiType 1.3.1 reference data and build fast_optitype indices')
    parser.add_argument('--data-dir', default=params['data_dir'], help='Target data directory (default: ./data)')
    parser.add_argument('--base-url', default=params['base_url'], help='Upstream OptiType 1.3.1 data base URL')
    parser.add_argument('--from-dir', default=params['from_dir'], help='Copy/convert from local OptiType data directory (offline)')
    parser.add_argument('--from-docker', default=params['from_docker'], help='Extract from local fred2/optitype Docker image (offline)')
    parser.add_argument('--build-index-bin', default=params['build_index_bin'], help='Path to build_index binary')
    parser.add_argument('--keep-h5', action='store_true', default=params['keep_h5'], help='Keep alleles.h5 after TSV export')
    indata['args'] = parser.parse_args()
    data_dir = Path(indata['args'].data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    dna_fa = data_dir / 'hla_reference_dna.fasta'
    rna_fa = data_dir / 'hla_reference_rna.fasta'
    table_tsv = data_dir / 'alleles_table.tsv'
    feat_tsv = data_dir / 'alleles_features.tsv'
    h5_path = data_dir / 'alleles.h5'
    #2 Populate FASTAs and TSVs via Docker, local directory, or upstream GitHub download.
    if indata['args'].from_docker:
        ok = extract_from_docker_v01(indata['args'].from_docker, data_dir)
        if not ok:
            print('Error: Docker extraction failed.', file=sys.stderr)
            return 1
    else:
        if indata['args'].from_dir:
            src_dir = Path(indata['args'].from_dir)
            for fname in ['hla_reference_dna.fasta', 'hla_reference_rna.fasta']:
                if not (data_dir / fname).is_file():
                    shutil.copy2(src_dir / fname, data_dir / fname)
            if (src_dir / 'alleles_table.tsv').is_file() and (src_dir / 'alleles_features.tsv').is_file():
                shutil.copy2(src_dir / 'alleles_table.tsv', table_tsv)
                shutil.copy2(src_dir / 'alleles_features.tsv', feat_tsv)
            elif (src_dir / 'alleles.h5').is_file():
                h5_path = src_dir / 'alleles.h5'
        else:
            base = indata['args'].base_url.rstrip('/')
            if not dna_fa.is_file():
                download_file_v01(f'{base}/hla_reference_dna.fasta', dna_fa)
            if not rna_fa.is_file():
                download_file_v01(f'{base}/hla_reference_rna.fasta', rna_fa)
            if not (table_tsv.is_file() and feat_tsv.is_file()) and not h5_path.is_file():
                download_file_v01(f'{base}/alleles.h5', h5_path)
        #3 Export alleles.h5 -> alleles_table.tsv + alleles_features.tsv if TSVs do not exist yet.
        if not (table_tsv.is_file() and feat_tsv.is_file()):
            if not h5_path.is_file():
                print(f'Error: missing {h5_path} and TSV exports.', file=sys.stderr)
                return 1
            exported = False
            try:
                exported = export_h5_with_h5py_v01(h5_path, table_tsv, feat_tsv)
            except ImportError:
                try:
                    exported = export_h5_with_pandas_v01(h5_path, table_tsv, feat_tsv)
                except ImportError:
                    print('Error: exporting alleles.h5 requires Python h5py (pip install h5py) or pandas+tables, or use --from-docker fred2/optitype.', file=sys.stderr)
                    return 1
            if not exported:
                return 1
            if not indata['args'].keep_h5 and h5_path.parent.resolve() == data_dir.resolve() and h5_path.is_file():
                h5_path.unlink()
    #4 Build pre-indexed dna_index.bin and rna_index.bin.
    pdata['index_built'] = run_build_index_v01(Path(indata['args'].build_index_bin), data_dir)
    if not pdata['index_built']:
        print('Error: build_index failed.', file=sys.stderr)
        return 1
    print('[setup_reference] Done! Reference FASTAs, TSVs, and binary indices are ready.', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main_v01())
