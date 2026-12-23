#!/usr/bin/env python3
#coding: utf-8
'''
fast_optitype 속성 테스트 및 불변 조건 검증 스위트.
개발 중 발견된 모든 경계 조건·버그와 암묵적 불변 조건을 자동 검증함.

사용 환경 (버전)
    - python: 3.8.10 (표준 라이브러리만 사용함)
    - fast_optitype: 1.0.0
'''

import gzip
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
BIN_PATH = ROOT_DIR / 'fast_optitype'
WRAPPER_PATH = ROOT_DIR / 'OptiTypePipeline.py'
DATA_DIR = ROOT_DIR / 'data'

params = {
    # 테스트 대상 fast_optitype 바이너리 경로
    'binary': str(BIN_PATH)
    # 테스트 대상 Python 래퍼 경로
    , 'wrapper': str(WRAPPER_PATH)
    # 레퍼런스 데이터 디렉토리 경로
    , 'data_dir': str(DATA_DIR)
    # 난수 시드 (재현성 보장)
    , 'seed': 20261223
}


def load_first_alleles_v01(fasta_path, limit=20):
    '''
    기능: FASTA 파일에서 앞쪽 N개 서열을 로드함.
    입력: fasta_path(Path), limit(int).
    출력: list of (allele_id, seq).
    '''
    #1 FASTA 레코드를 순서대로 읽어 최대 limit개를 수집함.
    records = []
    cur_id = None
    cur_seq = []
    with open(fasta_path, 'r') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if cur_id is not None:
                    records.append((cur_id, ''.join(cur_seq).upper()))
                    if len(records) >= limit:
                        return records
                cur_id = line[1:].split()[0]
                cur_seq = []
            else:
                cur_seq.append(line)
    if cur_id is not None and len(records) < limit:
        records.append((cur_id, ''.join(cur_seq).upper()))
    return records

#indata['alleles'] = load_first_alleles_v01(DATA_DIR / 'hla_reference_dna.fasta', 20)


def test_pigeonhole_math_invariant_v01():
    '''
    기능: 불변 조건 2 (모든 L>=14에서 14-mer, 모든 L>=34에서 16-mer 피전홀 100% 민감도) 검증.
    입력: 없음.
    출력: bool (통과 시 True).
    '''
    #1 L=14..1000 전체 구간에 대해 razers3 -i 97 최대오류와 비중첩 세그먼트 길이를 전수 검증함.
    for length in range(14, 1001):
        max_err = int(math.floor(length * (1.0 - 97.0 / 100.0)))
        seg_len = length // (max_err + 1)
        assert seg_len >= 14, f"Pigeonhole 14-mer violated at L={length}: e={max_err}, seg={seg_len}"
        if length >= 34:
            assert seg_len >= 16, f"Pigeonhole 16-mer violated at L={length}: e={max_err}, seg={seg_len}"
    print("[PASS] Invariant 2: Pigeonhole 14-mer (L>=14) & 16-mer (L>=34) sensitivity across L=14..1000")
    return True

#pdata['pigeonhole_ok'] = test_pigeonhole_math_invariant_v01()


def test_cli_validation_and_zero_tempfiles_v01():
    '''
    기능: CLI 인자 검증(OptiType 1.3.1 호환) 및 중간 임시파일 무잔존 검증.
    입력: 없음.
    출력: bool.
    '''
    #1 잘못된 beta, enumerate, 혼합 확장자 입력이 0이 아닌 코드로 종료되는지 확인함.
    with tempfile.TemporaryDirectory() as tmpd:
        fq1 = Path(tmpd) / 'a_R1.fastq'
        fq2 = Path(tmpd) / 'a_R2.fq'
        fq1.write_text('@r1\n' + 'A' * 60 + '\n+\n' + 'I' * 60 + '\n')
        fq2.write_text('@r1\n' + 'A' * 60 + '\n+\n' + 'I' * 60 + '\n')
        # 잘못된 beta >= 0.1
        r_beta = subprocess.run([str(BIN_PATH), '-i', str(fq1), '-d', '-b', '0.1', '-o', tmpd], capture_output=True)
        assert r_beta.returncode != 0, "beta=0.1 should fail"
        # 잘못된 enumerate <= 0
        r_enum = subprocess.run([str(BIN_PATH), '-i', str(fq1), '-d', '-e', '0', '-o', tmpd], capture_output=True)
        assert r_enum.returncode != 0, "enumerate=0 should fail"
        # 혼합 확장자 (.fastq + .fq)
        r_mix = subprocess.run([str(BIN_PATH), '-i', str(fq1), str(fq2), '-d', '-o', tmpd], capture_output=True)
        assert r_mix.returncode != 0, "Mixed extensions should fail"
        # --help 정상 종료 (바이너리 + Python 래퍼)
        r_h1 = subprocess.run([str(BIN_PATH), '--help'], capture_output=True)
        r_h2 = subprocess.run([sys.executable, str(WRAPPER_PATH), '--help'], capture_output=True)
        assert r_h1.returncode == 0 and r_h2.returncode == 0, "--help failed"
    print("[PASS] CLI compatibility & input validation (beta, enumerate, mixed ext, --help)")
    return True

#pdata['cli_ok'] = test_cli_validation_and_zero_tempfiles_v01()


def test_parallel_gzip_and_fastq_seams_v01():
    '''
    기능: 병렬 추측 DEFLATE 압축 해제, '@'로 시작하는 quality 줄, CRLF, 청크 경계, 단일/다중 멤버 gzip 무결성 검증.
    입력: 없음.
    출력: bool.
    '''
    #1 DNA 레퍼런스 실제 서열(A, B, C 각 2개 allele)과 비-HLA 노이즈 리드 40,000개를 섞어 12MB+ FASTQ 생성.
    rng = random.Random(params['seed'])
    alleles = load_first_alleles_v01(DATA_DIR / 'hla_reference_dna.fasta', 12000)
    by_loc = {'A': [], 'B': [], 'C': []}
    table = {}
    with open(DATA_DIR / 'alleles_table.tsv') as tf:
        hdr = tf.readline().strip().split('\t')
        for line in tf:
            parts = line.strip().split('\t')
            table[parts[0]] = dict(zip(hdr, parts))
    for aid, seq in alleles:
        base = aid.split('_')[0]
        loc = table[base]['locus']
        if loc in by_loc and int(table[base]['flags']) == 0 and len(by_loc[loc]) < 2:
            if not any(table[x[0].split('_')[0]]['4digit'] == table[base]['4digit'] for x in by_loc[loc]):
                by_loc[loc].append((aid, seq))
    chosen = by_loc['A'] + by_loc['B'] + by_loc['C']
    assert len(chosen) == 6
    comp = str.maketrans('ACGT', 'TGCA')
    def revcomp(s):
        return s.translate(comp)[::-1]
    with tempfile.TemporaryDirectory() as tmpd:
        fq1_raw = Path(tmpd) / 'sim_R1.fastq'
        fq2_raw = Path(tmpd) / 'sim_R2.fastq'
        fq1_gz = Path(tmpd) / 'sim_R1.fastq.gz'
        fq2_gz = Path(tmpd) / 'sim_R2.fastq.gz'
        #2 일부 quality 줄이 '@'와 '+'로 시작하도록 구성해 청크 경계 동기화 버그를 집중 검증함.
        bases = 'ACGT'
        with open(fq1_raw, 'wb') as f1, open(fq2_raw, 'wb') as f2:
            # 노이즈 35,000쌍 (~12 MB -> 병렬 추측 gzip 트리거!) + HLA 600쌍 분산 배치
            hla_positions = set(rng.sample(range(35600), 600))
            for idx_r in range(35600):
                if idx_r in hla_positions:
                    _, seq = chosen[idx_r % 6]
                    p1 = rng.randint(0, len(seq) - 250)
                    s1 = seq[p1:p1 + 100]
                    s2 = revcomp(seq[p1 + 100:p1 + 200])
                else:
                    # cutadapt-style 가변 길이 리드(150/100/53/18bp) 혼합 -> 파서 라인 동기화 회귀 검증
                    rlen1 = (150, 100, 53, 18)[idx_r & 3]
                    rlen2 = (150, 100, 61, 22)[idx_r & 3]
                    s1 = ''.join(bases[rng.randint(0, 3)] for _ in range(rlen1))
                    s2 = ''.join(bases[rng.randint(0, 3)] for _ in range(rlen2))
                # quality 첫 글자에 의도적으로 '@'와 '+' 삽입 (FASTQ 청크 경계 오탐 방지 속성 테스트)
                q1 = '@' + '+' + 'I' * (len(s1) - 2)
                q2 = '@' + '@' + 'I' * (len(s2) - 2)
                eol = '\r\n' if (idx_r % 5 == 0) else '\n'
                f1.write(f"@READ_{idx_r}/1 extra_info{eol}{s1}{eol}+{eol}{q1}{eol}".encode())
                f2.write(f"@READ_{idx_r}/2 extra_info{eol}{s2}{eol}+{eol}{q2}{eol}".encode())
        #3 표준 단일 스트림 gzip 압축 (4MB 이상 -> 병렬 추측 DEFLATE 경로 실행 유도)
        for src, dst in [(fq1_raw, fq1_gz), (fq2_raw, fq2_gz)]:
            with open(src, 'rb') as fi, gzip.open(dst, 'wb', compresslevel=1) as fo:
                shutil.copyfileobj(fi, fo)
        out_raw = Path(tmpd) / 'out_raw'
        out_gz = Path(tmpd) / 'out_gz'
        out_py = Path(tmpd) / 'out_py'
        #4 비압축 FASTQ, 병렬 GZIP FASTQ, Python 래퍼 실행 결과를 대조함.
        r1 = subprocess.run([str(BIN_PATH), '-i', str(fq1_raw), str(fq2_raw), '-d', '-o', str(out_raw), '-p', 'sim', '--threads', '16', '-v'], capture_output=True, text=True)
        r2 = subprocess.run([str(BIN_PATH), '-i', str(fq1_gz), str(fq2_gz), '-d', '-o', str(out_gz), '-p', 'sim', '--threads', '16', '-v'], capture_output=True, text=True)
        r3 = subprocess.run([sys.executable, str(WRAPPER_PATH), '-i', str(fq1_gz), str(fq2_gz), '-d', '-o', str(out_py), '-p', 'sim', '--threads', '16'], capture_output=True, text=True)
        assert r1.returncode == 0, f"raw failed: {r1.stderr}"
        assert r2.returncode == 0, f"gz failed: {r2.stderr}"
        assert r3.returncode == 0, f"wrapper failed: {r3.stderr}"
        assert 'crc=1' in r2.stdout, f"CRC verification missing in verbose output: {r2.stdout}"
        tsv_raw = (out_raw / 'sim_result.tsv').read_text()
        tsv_gz = (out_gz / 'sim_result.tsv').read_text()
        tsv_py = (out_py / 'sim_result.tsv').read_text()
        assert tsv_raw == tsv_gz == tsv_py, f"Mismatch:\nRAW:\n{tsv_raw}\nGZ:\n{tsv_gz}\nPY:\n{tsv_py}"
        #5 중간 파일 무잔존 검증 (오직 tsv와 pdf 2개만 존재해야 함)
        files_gz = sorted(p.name for p in out_gz.iterdir())
        assert files_gz == ['sim_coverage_plot.pdf', 'sim_result.tsv'], f"Unexpected leftover files: {files_gz}"
        #6 PDF 매직 헤더 및 EOF 검증
        pdf_bytes = (out_gz / 'sim_coverage_plot.pdf').read_bytes()
        assert pdf_bytes.startswith(b'%PDF-1.4') and b'%%EOF' in pdf_bytes[-32:], "Invalid PDF structure"
    print("[PASS] Parallel speculative GZIP + '@'/CRLF seam sync + wrapper + zero leftover files")
    return True

#pdata['gzip_seam_ok'] = test_parallel_gzip_and_fastq_seams_v01()


def test_long_short_n_and_enumerate_v01():
    '''
    기능: 단리드(L<34), 장리드(L>248), N 염기 포함 리드, single-end 모드, --enumerate 3, --beta 0.0 검증.
    입력: 없음.
    출력: bool.
    '''
    #1 DNA 레퍼런스 3개 locus(A, B, C)에서 다양한 길이(20bp, 100bp+N, 270bp 장리드)를 합성함.
    alleles = load_first_alleles_v01(DATA_DIR / 'hla_reference_dna.fasta', 12000)
    table = {}
    with open(DATA_DIR / 'alleles_table.tsv') as tf:
        hdr = tf.readline().strip().split('\t')
        for line in tf:
            parts = line.strip().split('\t')
            table[parts[0]] = dict(zip(hdr, parts))
    by_loc = {}
    for aid, seq in alleles:
        base = aid.split('_')[0]
        loc = table[base]['locus']
        if loc in ('A', 'B', 'C') and int(table[base]['flags']) == 0 and loc not in by_loc:
            by_loc[loc] = (aid, seq)
    with tempfile.TemporaryDirectory() as tmpd:
        fq_se = Path(tmpd) / 'edge_se.fastq'
        with open(fq_se, 'w') as fh:
            rid = 0
            for loc in ('A', 'B', 'C'):
                _, seq = by_loc[loc]
                # 100bp 정상 + 1개 N 포함 리드 (허용오류 3 >= 1 -> 반드시 매핑되어야 함)
                for off in range(100, 1100, 50):
                    s = seq[off:off + 100]
                    s_n = s[:40] + 'N' + s[41:]
                    fh.write(f"@r{rid}\n{s_n}\n+\n{'I'*len(s_n)}\n")
                    rid += 1
                # 270bp 장리드 (> MAX_TILE_READ_LEN=248 -> direct full fallback 경로 테스트!)
                s_long = seq[200:470]
                fh.write(f"@r{rid}\n{s_long}\n+\n{'I'*len(s_long)}\n")
                rid += 1
                # 25bp 단리드 (14 <= L <= 33 -> inv14 경로 테스트!)
                s_short = seq[500:525]
                fh.write(f"@r{rid}\n{s_short}\n+\n{'I'*len(s_short)}\n")
                rid += 1
        out_se = Path(tmpd) / 'out_se'
        r = subprocess.run([str(BIN_PATH), '-i', str(fq_se), '-d', '-e', '3', '-b', '0.009', '-o', str(out_se), '-p', 'edge'], capture_output=True, text=True)
        assert r.returncode == 0, f"edge_se failed: {r.stderr}"
        lines = (out_se / 'edge_result.tsv').read_text().strip().splitlines()
        assert len(lines) >= 2, f"Expected >=1 solution row, got: {lines}"
        #2 enumerate 해들의 Objective가 단조 비증가인지 검증함.
        objs = [float(ln.split('\t')[-1]) for ln in lines[1:]]
        for i in range(len(objs) - 1):
            assert objs[i] >= objs[i + 1] - 1e-6, f"Non-monotonic enumeration objectives: {objs}"
        #3 모든 합성 리드(66개)가 정상 매핑되었는지 검증함.
        top_reads = float(lines[1].split('\t')[-2])
        assert top_reads == 66.0, f"Expected all 66 reads (incl. N, 25bp, 270bp) to map, got {top_reads}"
    print("[PASS] Short reads (25bp inv14), long reads (270bp), N-base reads, single-end & --enumerate 3 monotonicity")
    return True

#pdata['edge_ok'] = test_long_short_n_and_enumerate_v01()


def test_strand_boundary_symmetry_v01():
    '''
    기능: 개발 중 발견된 SeqAn 2.4.0 RazerS3 컨티그 양끝 오버행(+1 패널티) 가닥 대칭성 버그 회귀 속성 테스트.
    입력: 없음.
    출력: bool.
    '''
    #1 HLA00001의 좌/우 끝 3bp 오버행 리드(정방향/역상보, 비동형중합체 'C')를 생성함.
    alleles = load_first_alleles_v01(DATA_DIR / 'hla_reference_dna.fasta', 5)
    seq = alleles[0][1]
    comp = str.maketrans('ACGT', 'TGCA')
    def revcomp(s):
        return s.translate(comp)[::-1]
    L = 101
    # FWD_L_over3 (NM=3, 통과), FWD_R_over3 (NM=4, 탈락), RC_R_over3 (NM=3, 통과), RC_L_over3 (NM=4, 탈락)
    fwd_l3 = 'CCC' + seq[:L - 3]
    fwd_r3 = seq[len(seq) - (L - 3):] + 'CCC'
    rc_r3 = revcomp(fwd_r3)
    rc_l3 = revcomp(fwd_l3)
    # 앵커 리드(정상 매핑 10개)와 함께 단일엔드 실행해 정확히 10 + 2 = 12개 리드가 매핑되는지 확인함.
    with tempfile.TemporaryDirectory() as tmpd:
        fq = Path(tmpd) / 'boundary.fastq'
        with open(fq, 'w') as fh:
            for k in range(10):
                s = seq[200 + k * 50:200 + k * 50 + L]
                fh.write(f"@anc{k}\n{s}\n+\n{'I'*L}\n")
            for name, s in [('fwd_l3', fwd_l3), ('fwd_r3', fwd_r3), ('rc_r3', rc_r3), ('rc_l3', rc_l3)]:
                fh.write(f"@{name}\n{s}\n+\n{'I'*L}\n")
        out_dir = Path(tmpd) / 'out'
        r = subprocess.run([str(BIN_PATH), '-i', str(fq), '-d', '-o', str(out_dir), '-p', 'bnd', '-v'], capture_output=True, text=True)
        assert r.returncode == 0, f"boundary test failed: {r.stderr}"
        assert 'R1_mapped=12' in r.stdout, f"Expected exactly 12 mapped reads (10 anchor + fwd_l3 + rc_r3), got:\n{r.stdout}"
    print("[PASS] Regression property test: SeqAn 2.4.0 RazerS3 fwd/rev contig-boundary overhang symmetry")
    return True

#pdata['boundary_ok'] = test_strand_boundary_symmetry_v01()


def test_sam_input_parity_v01():
    '''
    기능: 네이티브 SAM 파서(XA 태그 포함)와 FASTQ 입력 모드의 타이핑 결과 일치를 검증함.
    입력: 없음.
    출력: bool.
    '''
    #1 DNA 레퍼런스 3개 locus 대표 allele로 합성 SAM 및 FASTQ 입력을 생성함.
    alleles = load_first_alleles_v01(DATA_DIR / 'hla_reference_dna.fasta', 12000)
    table = {}
    with open(DATA_DIR / 'alleles_table.tsv') as tf:
        hdr = tf.readline().strip().split('\t')
        for line in tf:
            parts = line.strip().split('\t')
            table[parts[0]] = dict(zip(hdr, parts))
    chosen = []
    seen_loc = set()
    for aid, seq in alleles:
        base = aid.split('_')[0]
        loc = table[base]['locus']
        if loc in ('A', 'B', 'C') and int(table[base]['flags']) == 0 and loc not in seen_loc:
            chosen.append((aid, seq, table[base]['4digit']))
            seen_loc.add(loc)
    assert len(chosen) == 3
    with tempfile.TemporaryDirectory() as tmpd:
        sam_p = Path(tmpd) / 'sim.sam'
        out_sam = Path(tmpd) / 'out_sam'
        #2 SAM 헤더 및 NM:i:0 정렬 레코드(각 allele당 10개 리드)를 작성함.
        with open(sam_p, 'w') as sf:
            sf.write("@HD\tVN:1.4\tSO:unsorted\n")
            for aid, seq, _ in chosen:
                sf.write(f"@SQ\tSN:{aid}\tLN:{len(seq)}\n")
            rid = 0
            for aid, seq, _ in chosen:
                for off in range(100, 1000, 90):
                    s = seq[off:off + 100]
                    sf.write(f"r{rid}\t0\t{aid}\t{off + 1}\t255\t100M\t*\t0\t0\t{s}\t{'I'*100}\tNM:i:0\n")
                    rid += 1
        #3 SAM 입력 모드로 fast_optitype을 실행하고 기대 4-digit allele 및 리드 수(30.0)를 확인함.
        r = subprocess.run([str(BIN_PATH), '-i', str(sam_p), '-d', '-o', str(out_sam), '-p', 'samtest'], capture_output=True, text=True)
        assert r.returncode == 0, f"SAM mode failed: {r.stderr}"
        lines = (out_sam / 'samtest_result.tsv').read_text().strip().splitlines()
        cols = lines[1].split('\t')
        assert float(cols[7]) == 30.0, f"Expected 30.0 mapped reads in SAM mode, got {cols}"
        got_alleles = set(cols[1:7])
        for _, _, fd in chosen:
            assert fd in got_alleles, f"Missing expected allele {fd} in SAM output {got_alleles}"
    print("[PASS] Native SAM input parser mode parity (header + NM tag + TSV/PDF)")
    return True

#pdata['sam_ok'] = test_sam_input_parity_v01()


def main_v01():
    '''
    기능: 전체 속성 테스트 스위트를 실행함.
    입력: 없음.
    출력: 종료 코드(int).
    '''
    #1 모든 속성 테스트를 순차 실행함.
    test_pigeonhole_math_invariant_v01()
    test_cli_validation_and_zero_tempfiles_v01()
    test_strand_boundary_symmetry_v01()
    test_parallel_gzip_and_fastq_seams_v01()
    test_long_short_n_and_enumerate_v01()
    test_sam_input_parity_v01()
    print("\nALL PROPERTY & INVARIANT TESTS PASSED!")
    return 0


if __name__ == '__main__':
    raise SystemExit(main_v01())
