#!/usr/bin/env python3
#coding: utf-8
'''
fast_optitype Python 3 진입점 (OptiType 1.3.1 CLI 100% 호환 래퍼).
C++17 고성능 엔진(fast_optitype)을 호출하여 4-digit HLA Class I 타이핑(TSV) 및 커버리지 플롯(PDF)을 생성함.

실행 예시:
    python3 OptiTypePipeline.py \
        -i sample_R1.fastq.gz sample_R2.fastq.gz \
        --dna \
        --beta 0.009 \
        --enumerate 1 \
        --outdir /path/to/outdir \
        --prefix sample \
        --config /path/to/config.ini \
        --max-cpu-pct 100 \
        --max-ram-pct 80 \
        --verbose

사용 환경 (버전)
    - python: 3.8.10 (표준 라이브러리만 사용함)
    - fast_optitype (C++17): 1.0.0 (OptiType 1.3.1 알고리즘 호환)
    - g++: 9.4.0
    - zlib: system
'''

import argparse
import os
import subprocess
import sys
from pathlib import Path

params = {
    # 입력 FASTQ 또는 SAM/BAM 파일 경로 목록 (1개: single-end, 2개: paired-end)
    'input': ['/path/to/sample_R1.fastq.gz', '/path/to/sample_R2.fastq.gz']
    # RNA-seq 모드 활성화 여부 (DNA 모드와 상호 배타적임)
    , 'rna': False
    # DNA/WES 모드 활성화 여부 (RNA 모드와 상호 배타적임)
    , 'dna': True
    # 동형접합(homozygosity) 검출용 beta 값 (허용 범위: 0.0 <= beta < 0.1)
    , 'beta': 0.009
    # 최적해 포함 출력할 상위 해의 개수 (1 이상 정수)
    , 'enumerate': 1
    # 결과 TSV 및 PDF 파일을 저장할 출력 디렉토리 경로
    , 'outdir': '/path/to/outdir'
    # 출력 파일명 접두사 (미지정 시 실행 시각 하위 디렉토리와 접두사를 자동 생성함)
    , 'prefix': None
    # 상세 실행 로그 출력 여부
    , 'verbose': False
    # OptiType 호환 config.ini 설정 파일 경로
    , 'config': str(Path(__file__).resolve().parent / 'config.ini')
    # 명시적 스레드 수 지정 (None이면 max_cpu_pct 기준 자동 설정함)
    , 'threads': None
    # 최대 CPU 사용률 백분율 (1..100, None이면 엔진 자동 최적지점: <=96코어 100%, >96코어 ~67%)
    , 'max_cpu_pct': None
    # 최대 RAM 사용률 백분율 (1..100, 기본값: 80)
    , 'max_ram_pct': 80.0
    # 사전 구축 레퍼런스 인덱스(dna_index.bin, rna_index.bin) 디렉토리 경로
    , 'data_dir': str(Path(__file__).resolve().parent / 'data')
    # C++17 네이티브 fast_optitype 실행 바이너리 경로
    , 'binary': str(Path(__file__).resolve().parent / 'fast_optitype')
}


def parse_args_v01(default_params):
    '''
    기능: OptiType 1.3.1과 동일한 이름의 명령행 인자와 자원 제어 옵션을 파싱함.
    입력: default_params(dict, 기본 옵션 저장 딕셔너리).
    출력: argparse.Namespace.
    '''
    #1 인자 파서를 생성하고 OptiType 1.3.1 호환 옵션을 등록함.
    parser = argparse.ArgumentParser(description='OptiType: 4-digit HLA typer (fast_optitype)', prog='OptiType')
    parser.add_argument('--input', '-i', nargs='+', required=True, metavar='FQ', help='Fastq (.fq/.fastq/.fq.gz/.fastq.gz) or .sam/.bam file(s). Max two files (paired-end).')
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--rna', '-r', action='store_true', help='Use with RNA sequencing data.')
    group.add_argument('--dna', '-d', action='store_true', help='Use with DNA sequencing data.')
    parser.add_argument('--beta', '-b', type=float, metavar='B', default=default_params['beta'], help='The beta value for homozygosity detection. Default: 0.009.')
    parser.add_argument('--enumerate', '-e', type=int, metavar='N', default=default_params['enumerate'], help='Number of enumerations. Default: 1.')
    parser.add_argument('--outdir', '-o', required=True, help='Specifies the out directory to which all files should be written.')
    parser.add_argument('--prefix', '-p', default=default_params['prefix'], dest='prefix', type=str, help='Specifies prefix of output files.')
    parser.add_argument('--verbose', '-v', required=False, action='store_true', help='Set verbose mode on.')
    parser.add_argument('--config', '-c', default=None, type=str, help='Path to config file. Default: config.ini alongside script.')
    #2 서버 자원 제어용 확장 옵션을 등록함.
    parser.add_argument('--threads', type=int, default=default_params['threads'], help='Explicit thread count override.')
    parser.add_argument('--max-cpu-pct', dest='max_cpu_pct', type=float, default=default_params['max_cpu_pct'], help='Maximum CPU utilization percent (1..100).')
    parser.add_argument('--max-ram-pct', dest='max_ram_pct', type=float, default=default_params['max_ram_pct'], help='Maximum RAM utilization percent (1..100).')
    parser.add_argument('--data-dir', dest='data_dir', type=str, default=default_params['data_dir'], help='Path to pre-built reference data directory.')
    #3 인자를 파싱하여 반환함.
    return parser.parse_args()

#indata['args'] = parse_args_v01(params)


def update_params_v01(base_params, args):
    '''
    기능: argparse 결과를 params 딕셔너리에 반영함.
    입력: base_params(dict), args(argparse.Namespace).
    출력: 갱신된 params(dict).
    '''
    #1 기본 파라미터를 복사하고 명령행 인자 값을 저장함.
    updated = dict(base_params)
    updated['input'] = list(args.input)
    updated['rna'] = bool(args.rna)
    updated['dna'] = bool(args.dna)
    updated['beta'] = float(args.beta)
    updated['enumerate'] = int(args.enumerate)
    updated['outdir'] = str(args.outdir)
    updated['prefix'] = args.prefix
    updated['verbose'] = bool(args.verbose)
    updated['config'] = args.config if args.config is not None else base_params['config']
    updated['threads'] = args.threads
    updated['max_cpu_pct'] = float(args.max_cpu_pct) if args.max_cpu_pct is not None else None
    updated['max_ram_pct'] = float(args.max_ram_pct)
    updated['data_dir'] = str(args.data_dir)
    #2 갱신된 파라미터 딕셔너리를 반환함.
    return updated

#pdata['params'] = update_params_v01(params, indata['args'])


def build_command_v01(run_params):
    '''
    기능: C++17 fast_optitype 바이너리 실행 명령어 목록을 구성함.
    입력: run_params(dict, 실행 파라미터 딕셔너리).
    출력: 명령어 리스트(list of str).
    '''
    #1 실행 파일 존재 여부를 확인함.
    binary_path = Path(run_params['binary'])
    if not binary_path.is_file():
        raise FileNotFoundError(f"fast_optitype 실행 파일이 없음: {binary_path}")
    #2 필수 인자(-i, -r/-d, -o)와 선택 인자(-b, -e, -p, -v, -c)를 구성함.
    cmd = [str(binary_path), '--input'] + list(run_params['input'])
    cmd.append('--rna' if run_params['rna'] else '--dna')
    cmd.extend(['--beta', str(run_params['beta'])])
    cmd.extend(['--enumerate', str(run_params['enumerate'])])
    cmd.extend(['--outdir', str(run_params['outdir'])])
    if run_params['prefix'] is not None:
        cmd.extend(['--prefix', str(run_params['prefix'])])
    if run_params['verbose']:
        cmd.append('--verbose')
    if run_params['config'] and os.path.isfile(run_params['config']):
        cmd.extend(['--config', str(run_params['config'])])
    #3 자원 제어 및 데이터 디렉토리 옵션을 추가함.
    if run_params['threads'] is not None:
        cmd.extend(['--threads', str(run_params['threads'])])
    if run_params['max_cpu_pct'] is not None:
        cmd.extend(['--max-cpu-pct', str(run_params['max_cpu_pct'])])
    cmd.extend(['--max-ram-pct', str(run_params['max_ram_pct'])])
    if run_params['data_dir'] and os.path.isdir(run_params['data_dir']):
        cmd.extend(['--data-dir', str(run_params['data_dir'])])
    #4 완성된 명령어 목록을 반환함.
    return cmd

#pdata['command'] = build_command_v01(pdata['params'])


def execute_fast_optitype_v01(command, verbose):
    '''
    기능: 구성된 C++17 fast_optitype 명령어를 실행하고 종료 코드를 반환함.
    입력: command(list of str), verbose(bool).
    출력: 프로세스 종료 코드(int).
    '''
    #1 verbose 모드이면 실행 명령어를 출력함.
    if verbose:
        print('[OptiTypePipeline.py] Executing:', ' '.join(command), flush=True)
    #2 하위 프로세스로 C++ 엔진을 실행하고 종료 코드를 반환함.
    completed = subprocess.run(command, check=False)
    return int(completed.returncode)

#pdata['returncode'] = execute_fast_optitype_v01(pdata['command'], pdata['params']['verbose'])

import time
def main_v01():
    '''
    기능: OptiTypePipeline.py 전체 실행 흐름을 제어함.
    입력: 없음 (sys.argv).
    출력: 프로세스 종료 코드(int).
    '''
    start=time.time()
    #1 입력 및 처리 데이터 저장용 indata, pdata 딕셔너리를 초기화함.
    indata = {}
    pdata = {}
    #2 명령행 인자를 파싱하고 params를 갱신함.
    indata['args'] = parse_args_v01(params)
    pdata['params'] = update_params_v01(params, indata['args'])
    #3 C++ 엔진 실행 명령어를 구성함.
    try:
        pdata['command'] = build_command_v01(pdata['params'])
    except FileNotFoundError as err:
        print(f"오류: {err}", file=sys.stderr)
        return 1
    #4 C++ 엔진을 실행하고 종료 코드를 반환함.
    pdata['returncode'] = execute_fast_optitype_v01(pdata['command'], pdata['params']['verbose'])
    end=time.time()
    print('Total time:',end-start,'Seconds')
    return pdata['returncode']


if __name__ == '__main__':
    raise SystemExit(main_v01())
