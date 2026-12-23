#!/usr/bin/env python3
#coding: utf-8
'''
원본 OptiType 1.3.1 출력물(TSV, PDF)과 fast_optitype 출력물의 동등성을 검증함.

사용 환경 (버전)
    - python: 3.8.10 (표준 라이브러리만 사용함)
'''

import argparse
import sys
from pathlib import Path

params = {
    # 원본 OptiType 결과 TSV 경로
    'orig_tsv': '/path/to/orig_result.tsv'
    # fast_optitype 결과 TSV 경로
    , 'fast_tsv': '/path/to/fast_result.tsv'
    # 수치 허용 오차 (코딩규약 기준: 0.00001 미만)
    , 'tol': 1e-5
}


def parse_optitype_tsv_v01(path):
    '''
    기능: OptiType 결과 TSV 파일을 파싱하여 행 목록을 반환함.
    입력: path(Path 또는 str).
    출력: list of dict (키: A, B, C(sorted tuple), Reads(float), Objective(float)).
    '''
    #1 TSV 파일을 읽어 헤더를 확인하고 각 솔루션 행을 파싱함.
    rows = []
    with open(path, 'r') as fh:
        lines = [ln.rstrip('\r\n') for ln in fh if ln.strip()]
    if len(lines) < 2:
        raise ValueError(f"TSV에 결과 행이 없음: {path}")
    for ln in lines[1:]:
        parts = ln.split('\t')
        if len(parts) < 9:
            raise ValueError(f"컬럼 수 부족({len(parts)}): {ln}")
        rows.append({
            'A': tuple(sorted([parts[1], parts[2]])),
            'B': tuple(sorted([parts[3], parts[4]])),
            'C': tuple(sorted([parts[5], parts[6]])),
            'raw': parts[1:7],
            'Reads': float(parts[7]),
            'Objective': float(parts[8]),
        })
    return rows

#indata['orig_rows'] = parse_optitype_tsv_v01(params['orig_tsv'])


def compare_tsv_v01(orig_path, fast_path, tol):
    '''
    기능: 원본과 fast_optitype TSV의 locus별 allele 집합, Reads, Objective 일치를 검증함.
    입력: orig_path(str), fast_path(str), tol(float).
    출력: bool (일치 시 True).
    '''
    #1 두 TSV를 로드함.
    r_orig = parse_optitype_tsv_v01(orig_path)
    r_fast = parse_optitype_tsv_v01(fast_path)
    if len(r_orig) != len(r_fast):
        print(f"[FAIL] 행 개수 불일치: orig={len(r_orig)} vs fast={len(r_fast)}")
        return False
    #2 각 행별로 A/B/C 집합, Reads, Objective를 비교함.
    all_ok = True
    for idx, (o, f) in enumerate(zip(r_orig, r_fast)):
        loc_ok = (o['A'] == f['A'] and o['B'] == f['B'] and o['C'] == f['C'])
        reads_diff = abs(o['Reads'] - f['Reads'])
        obj_diff = abs(o['Objective'] - f['Objective'])
        if not loc_ok or reads_diff >= tol or obj_diff >= tol:
            print(f"[FAIL] Row {idx} 불일치:")
            print(f"  ORIG: {o['raw']} Reads={o['Reads']} Obj={o['Objective']}")
            print(f"  FAST: {f['raw']} Reads={f['Reads']} Obj={f['Objective']}")
            print(f"  reads_diff={reads_diff:.3e}, obj_diff={obj_diff:.3e}")
            all_ok = False
        else:
            print(f"[PASS] Row {idx}: A={f['A']} B={f['B']} C={f['C']} Reads={f['Reads']} (diff={reads_diff:.1e}) Obj={f['Objective']} (diff={obj_diff:.1e})")
    return all_ok

#pdata['match'] = compare_tsv_v01(params['orig_tsv'], params['fast_tsv'], params['tol'])


def main_v01():
    '''
    기능: 명령행 인자를 받아 TSV 동등성을 비교함.
    입력: sys.argv.
    출력: 종료 코드(0=일치, 1=불일치).
    '''
    #1 인자를 파싱함.
    parser = argparse.ArgumentParser(description='Compare original OptiType TSV vs fast_optitype TSV')
    parser.add_argument('--orig', required=True, help='Original OptiType *_result.tsv')
    parser.add_argument('--fast', required=True, help='fast_optitype *_result.tsv')
    parser.add_argument('--tol', type=float, default=params['tol'], help='Numeric tolerance (default: 1e-5)')
    args = parser.parse_args()
    #2 비교를 실행하고 종료 코드를 반환함.
    return 0 if compare_tsv_v01(args.orig, args.fast, args.tol) else 1


if __name__ == '__main__':
    raise SystemExit(main_v01())
