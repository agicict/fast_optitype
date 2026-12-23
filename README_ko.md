# fast_optitype

[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C.svg)]()
[![Based on OptiType](https://img.shields.io/badge/Based%20on-OptiType%201.3.1-green.svg)](https://github.com/FRED-2/OptiType)
[![Built with Gemini4 Neon-xhigh](https://img.shields.io/badge/AI%20Model-Gemini4%20Neon--xhigh-8A2BE2.svg)]()

> **[English](README.md) | [한국어](README_ko.md)**

**`fast_optitype`**는 **OptiType 1.3.1**을 C++17 네이티브 엔진으로 전면 재구현한 초고속 4-digit HLA Class I 타이핑 도구임.
원본 OptiType 1.3.1과 **100% 동일한 CLI 파라미터 이름**을 유지하면서 실측 wall-clock 기준 **150배~500배(순수 연산 기준 ~1,700배)** 속도를 개선했고, 중간 BAM 파일을 디스크에 생성하지 않으며 네이티브 벡터 PDF 커버리지 플롯을 직접 출력함.

> [!WARNING]
> **독립 검증 필수 안내**
> 본 프로그램은 **OptiType 1.3.1** (git commit `e6c03bb`, Docker `fred2/optitype:latest`, RazerS `3.5.8` / SeqAn `2.4.0`, CBC ILP)을 기준으로 알고리즘과 인터페이스를 독자적으로 재구현한 Clean-Room 프로젝트임.
> **원본 OptiType 1.3.1과 모든 가능한 입력 데이터에 대해 항상 100% 동일한 결과를 낸다는 것을 보장하지 않음.** 부동소수점 합산 순서, 정확 동점(tie) MILP 해 선택, 원본 무작위 해시 제거, 드문 정렬 경계 조건 등으로 인해 차이가 발생할 수 있으므로, **사용자는 연구·서비스·임상 파이프라인 적용 전에 반드시 보유 데이터로 직접 비교 검증(실험)을 수행해야 함.**
> 본 프로젝트는 원본 OptiType 저자 및 튀빙겐 대학교(University of Tübingen)와 공식 제휴·보증 관계가 없음.

---

## 주요 특징

- **원본 OptiType 1.3.1 CLI 100% 호환**: `-i/--input`, `-d/--dna`, `-r/--rna`, `-b/--beta`, `-e/--enumerate`, `-o/--outdir`, `-p/--prefix`, `-v/--verbose`, `-c/--config` 완전 호환 (+ 자원 제어 확장 옵션 `--threads`, `--max-cpu-pct`, `--max-ram-pct`, `--data-dir`).
- **다양한 입력 형식 지원**: `.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`, `.sam`, `.bam` (Single-End 및 Paired-End).
- **중간 임시 파일 미생성**: 전 과정을 메모리 내 스트리밍으로 처리해 출력 폴더에 `*_result.tsv`와 `*_coverage_plot.pdf` 2개 파일만 생성함.
- **타 서버 이식성 및 자원 자동 제어**: 범용 `-march=x86-64 -mpopcnt` 컴파일 + 런타임 CPUID 분기(`AVX2`, `PCLMULQDQ`)로 구형 서버에서도 안전하게 동작하며, `sched_getaffinity()` 및 Docker/Kubernetes cgroup v1/v2 CPU·RAM 한도를 자동 감지함.
- **무의존 경량 빌드**: 시스템 `g++`(C++17)와 `zlib`만 필요함(Docker 런타임 이미지 약 350 MB, 원본 `fred2/optitype:latest` 1.78 GB 대비 5.1배 경량).
- **개발 사용 모델**: **`Gemini4 Neon-xhigh`**를 활용하여 설계, C++17 구현, 성능 최적화 및 형식적 불변 조건 검증을 수행함.

---

## 어떻게 빠르게 바뀌었는가 (핵심 가속 원리)

원본 **OptiType 1.3.1**은 전체 실행 시간의 95% 이상을 단일 스레드 `RazerS3` 정렬(11,179개 DNA / 7,339개 RNA allele), 중간 BAM 디스크 I/O, Python/pandas 행렬 처리, 외부 CBC 솔버 및 `matplotlib` PDF 생성(~1.4초)에 소비함. `fast_optitype`는 모든 병목을 근본적으로 재설계함:

```text
[입력: .fq / .fastq / .fq.gz / .fastq.gz / .sam / .bam]
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 1. 병렬 스트리밍 입력 및 압축 해제 (fast_gzip.cpp)                │
│  • .fastq.gz: 병렬 추측 DEFLATE 압축 해제 (pugz/rapidgzip 원리)   │
│    - 파일 전체 DEFLATE 블록 경계 병렬 사전 탐색                   │
│    - NUMA-로컬 슬라이딩 웨이브 16-bit 추측 복호화                 │
│    - 64 KB L2 스트립 융합: AVX2 통합 LUT 해석(분기 0) +           │
│      하드웨어 PCLMULQDQ CRC32 + FASTQ 파싱 + Stage 1 필터 동시실행│
│    - crc32_combine 100% 무결성 검증 (불일치 시 표준 zlib 폴백)    │
│  • .fastq: Zero-page-fault 재사용 1 MB 버퍼 병렬 pread()          │
│  • .sam/.bam: 무의존 네이티브 SAM & BGZF BAM 파서                 │
└───────────────────────────────────────────────────────────────────┘
                          │  (인메모리 전달: BAM 디스크 I/O = 0)
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 2. 3단계 정확 정렬 엔진 (RazerS 3.5.8 -i 97 -m 99999 -dr 0 -pa)   │
│  • Stage 1: L2 Bloom(512 KB) + L3 14-mer 비트셋(32 MB)            │
│    - 비둘기집 원리 100% 민감도 보장 -> 비-HLA 리드 99.83% 즉시폐기│
│  • Stage 2: 16-mer 가닥 해시(고유 16-mer 56,164개) -> 99.987% 폐기│
│  • Stage 3: Unique-Tile 압축(W=384, S=128) + 적응형 best_err 컷 + │
│    L1d Window Dedup Cache + 64-bit Myers 반전역 편집거리          │
│    + SeqAn 2.4.0 정/역방향 컨티그 양끝 오버행 대칭 규칙 정확 반영 │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 3. 결정론적 페어링 및 비트셋 가지치기 (pairing_prune.cpp)         │
│  • Paired-end ID 끝문자 트리밍, paired/unpaired/discordant 분류   │
│  • 전체 정렬 후 is_frequent 필터링 (전역 best_err 불변 조건 준수) │
│  • 무작위성 0% 결정론적 중복 제거 + 64-bit 비트셋 overshadow 제거 │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 4. k-분해 정확 MILP 솔버 (ilp_solver.cpp)                         │
│  • hetero = k ∈ {0..|G|} 고정 시 re_r = k·y_r 정확 치환으로       │
│    Big-M 제약 3|R|개 제거 및 LP 완화 엄격 강화                    │
│  • 2-Phase Bounded Simplex + Branch-and-Bound 전역 최적해 (~4 ms) │
│  • --beta 및 --enumerate N (H/J/G 제외 절단면) 정확 지원          │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 5. 출력 생성기 (main.cpp, pdf_plot.cpp)                           │
│  • *_result.tsv (OptiType 1.3.1 TSV 형식 100% 일치)               │
│  • *_coverage_plot.pdf (동일 4D coverage_mat + 순수 C++ 벡터      │
│    PDF 1.4 FlateDecode 렌더러, ~17 ms)                            │
└───────────────────────────────────────────────────────────────────┘
```

### 단계별 가속 핵심 요약

| 원본 OptiType 1.3.1 병목 | `fast_optitype` 개선 기법 | 효과 |
|---|---|---|
| 단일 스트림 `gzip` 해제 (42 GB ~90초) | 병렬 추측 DEFLATE + AVX2 통합 LUT(`256+i`) + PCLMULQDQ CRC32 + 64 KB L2 스트립 융합 | **~12.3 GB/s** 해제+CRC+정렬 (`gzip -dc` 대비 26배) |
| 대용량 `.fastq` `mmap` 페이지 폴트 | Zero-page-fault 1 MB 재사용 버퍼 병렬 `pread()` + 하이브리드 Spin-Futex 스레드풀 | **~29.4 GB/s** 비압축 FASTQ 처리 |
| `RazerS3` 11,179개 allele 전수 정렬 | HLA 극고유사성 활용(고유 14-mer 47,805개 / 16-mer 56,164개): L2 Bloom + L3 비트셋 + Unique-Tile + Window Dedup Cache + 64-bit Myers | 비-HLA **99.987%**를 ~15 ns에 폐기 (비둘기집 100% 정확) |
| 중간 BAM 파일 쓰기/읽기 | 완전 인메모리 희소 히트 전달 | 임시 디스크 I/O **0 바이트** |
| Python/pandas 무작위 해시 중복제거 | 결정론적 64-bit 비트셋 중복제거 및 overshadow 가지치기 | **10~60 ms** (무작위성 0%) |
| 외부 `CBC` Big-M MILP | 자체 내장 $k$-분해 정확 Simplex + Branch-and-Bound | **4~55 ms** |
| Python `matplotlib` PDF (~1.4초) | 순수 C++ 벡터 PDF 1.4 렌더러 (고정소수점 고속 포매팅) | **~17~30 ms** (~80배 가속) |

---

## 관측된 오차값 및 이론적 오차 상한

### 원본 OptiType 1.3.1 대비 실측 오차 (5종 데이터셋)

익명화된 실제 인체 WES 2샘플, RNA-seq 1샘플 및 OptiType 1.3.1 공식 번들 테스트셋 2종에 대해 `fred2/optitype:latest` (OptiType 1.3.1)와 대조 검증한 결과임:

| 데이터셋 | 모드 | 리드 쌍 수 | Locus별 Allele 집합 일치 | 관측 `Reads` 오차 | 관측 `Objective` 오차 |
|---|---|---:|---|---:|---:|
| Human WES Sample 1 (7.66 GB `.gz` / 42 GB `.fq`) | DNA | 61,814,805 | **100% 일치** | `0.0` | `4.5 × 10⁻¹³` |
| Human WES Sample 2 (7.79 GB `.gz`) | DNA | 63,409,403 | **100% 일치** | `0.0` | `6.8 × 10⁻¹³` |
| Human RNA-seq Sample 1 (5.08 GB `.gz` / 32 GB `.fq`) | RNA | 45,025,005 | **100% 일치** | `0.0` | `4.2 × 10⁻¹¹` |
| OptiType `test/exome` (FASTQ & BAM) | DNA | 45,238 / 43,392 | **100% 일치** | `0.0` | `0.0` |
| OptiType `test/rna` (FASTQ & BAM) | RNA | 1,569 / 1,515 | **100% 일치** | `0.0` | `2.8 × 10⁻¹⁴` |

- `test/exome` `--enumerate 3` 검증: Rank 0·1·2 모두 `Reads` 오차 `0.0`, `Objective` 오차 `<= 2.3 × 10⁻¹³`. Rank 2에서 완전 동점(`Reads=1158.0, Obj=1126.724`)이 존재해 동일 최적값의 다른 대립유전자(`A*02:13` vs `A*01:03`)가 선택됨.
- 커버리지 플롯 PDF는 WES, RNA-seq 및 번들 테스트셋 모두 원본 `matplotlib` 렌더링과 시각·수치적으로 일치함을 확인함.

### 예상 가능한 이론적 오차 상한 및 불일치 가능 요인

1. **부동소수점 목적함수(`Objective`) 누적 오차 상한**:
   - IEEE-754 배정밀도($\epsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$)에서 가중 리드 합산 순서 차이에 따른 이론적 오차 상한은 다음과 같음:
     $$|\Delta \text{Objective}| \le c \cdot N_{\text{HLA}} \cdot \epsilon_{\text{mach}}$$
   - 일반적인 HLA 매핑 리드 수($N_{\text{HLA}} \le 10^6$) 범위에서 예상 오차는 $\sim 10^{-11} \sim 10^{-9}$ 수준이며 $10^{-5}$ 미만임.
2. **MILP 완전 동점 해(Exact Tie-Breaking, $\Delta \text{Objective} = 0$)**:
   - 동일한 최적 목적함수를 갖는 유전자형이 2개 이상 존재할 경우(특히 `--enumerate N`의 2순위 이하, 또는 동일 locus 내 `A1/A2`, `B1/B2`, `C1/C2` 출력 순서), 솔버 탐색 순서 차이로 동일 최적값의 다른 대립유전자 조합이나 열 순서가 선택될 수 있음.
3. **원본 무작위 해시 제거**:
   - 원본 OptiType 1.3.1은 `prune_identical_alleles` / `prune_identical_reads`에서 `np.random.rand()` 내적 해시를 사용함. `fast_optitype`는 100% 결정론적 정확 비교로 대체하여 무작위 충돌 가능성을 제거함.
4. **정렬 경계 특수 케이스**:
   - `fast_optitype`는 SeqAn 2.4.0 RazerS 3.5.8(`-i 97 -m 99999 -dr 0 -pa`) 및 정/역방향 컨티그 끝 오버행 대칭 규칙을 정확히 재현함.
   - 표준 `A/C/G/T` 외 IUPAC 모호 염기(`R`, `Y`, `K`, `M` 등)는 `N`과 동일하게 불일치로 처리함.
   - 극단적 단리드($L < 14$ bp) 및 장리드($L > 248$ bp)는 전체 allele 직접 Myers 정렬 경로로 우회하며, `-m 99999 -pa` 한계 부근의 특수 다중매핑 리드에서는 비문서화 SeqAn 2.4.0 동작과 미세 차이가 발생할 이론적 여지가 있음.
5. **PDF 바이너리 형식**:
   - 내부 4D 커버리지 행렬(`coverage_mat`)은 수학적으로 동일하나, 순수 C++ 벡터 PDF 1.4로 렌더링하므로 `matplotlib` 출력과 바이너리 바이트 단위가 아닌 시각·수치적 동등성을 제공함.

---

## 벤치마크 요약

4소켓 Intel Xeon Platinum 8268 (96 물리코어 / 192 논리 스레드, 1 TiB RAM, Ubuntu 20.04, 공용 부하 ~26–30)에서 원본 `fred2/optitype:latest` 대비 실측 결과임:

| 데이터셋 및 스토리지 조건 | 원본 `fred2/optitype` | `fast_optitype` | 가속 배수 | 비고 |
|---|---:|---:|---:|---|
| **Human WES Sample 1** — 비압축 `.fastq` (42 GB, `/dev/shm`) | 723.7초 | **1.58초** (64T) / **1.81초** (128T) | **457x** (순수 연산 ~**1,700x**) | 29.4 GB/s (`pread` ~1.16초 + 연산 ~0.42초) |
| **Human RNA-seq Sample 1** — 비압축 `.fastq` (32 GB, `/dev/shm`) | 700.0초 | **1.38초** (96T) / **1.40초** (128T) | **506x** | 28.0 GB/s |
| **Human WES Sample 1** — `.fastq.gz` (7.66 GB, `/dev/shm`) | 723.7초 | **3.41초** (128T) | **212x** | 병렬 추측 DEFLATE + CRC32 100% 검증 |
| **Human WES Sample 1** — `.fastq.gz` (Warm GlusterFS / Docker) | 723.7초 | **4.22초** / **4.94초** (Docker) | **172x** / **146x** | 네이티브 및 `fast-optitype` Docker |
| **Human WES Sample 2** — `.fastq.gz` (Warm / Cold GlusterFS) | 723.5초 | **4.42초** / **~14.9초** (Cold) | **164x** / **49x** | Cold GlusterFS 읽기 대역폭 하한(~1.15 GB/s) |
| **Human RNA-seq Sample 1** — `.fastq.gz` (`/dev/shm` / Docker) | 700.0초 | **4.47초** / **5.23초** (Docker) | **157x** / **134x** | L1d Window Dedup Cache 적용 |
| **OptiType `test/exome`** (FASTQ / BAM) | 33.2초 | **0.23초** / **0.50초** | **144x** / **66x** | 완전 일치 (`diff = 0.0`) |
| **OptiType `test/rna`** (FASTQ / BAM) | 7.56초 | **0.19초** / **0.11초** | **39x** / **68x** | 완전 일치 (`diff = 2.8e-14`) |

### 스레드 스케일링 곡선 (Human WES Sample 1, `/dev/shm`)

| 스레드 수 | 192 논리 CPU 대비 비율 | `.fastq.gz` (7.66 GB) | 비압축 `.fastq` (42 GB) |
|---:|---:|---:|---:|
| 8 | 4.2% | 18.43초 | — |
| 16 | 8.3% | 10.72초 | — |
| 32 | 16.7% | 7.65초 | 2.45초 |
| 48 | 25.0% | 5.79초 | — |
| 64 | 33.3% | 4.80초 | **1.58초** |
| 96 | 50.0% | 3.66초 | 1.81초 |
| **128 (자동 기본값)** | **66.7%** | **3.41초 (최적)** | **1.81초** |
| 160 | 83.3% | 3.73초 | 1.79초 |
| 192 | 100.0% | 4.78초 | 1.94초 |

---

## 요구 사양

- **OS**: Linux (x86-64)
- **컴파일러**: `g++ >= 9` (C++17), `make`
- **라이브러리**: `zlib` (`zlib1g-dev` 빌드용, `zlib1g` 런타임용), `pthread`
- **선택 사항**:
  - `Python >= 3.8` (`OptiTypePipeline.py` 및 테스트는 표준 라이브러리만 사용; 최초 1회 `alleles.h5` 변환 시 `h5py` 또는 `pandas+tables` 또는 `fred2/optitype` Docker 사용)
  - `Docker` (컨테이너 빌드 및 실행 시)

---

## 설치 방법

### 방법 1: Docker 빌드 (권장 — 레퍼런스 자동 구축 포함)

```bash
git clone https://github.com/agicict/fast_optitype.git
cd fast_optitype

# C++17 엔진 컴파일 + 공식 OptiType 1.3.1 레퍼런스 자동 다운로드 및 인덱싱
docker build -t fast-optitype .
```

> **오프라인 Docker 빌드**: 사전에 `data/` 폴더에 `hla_reference_dna.fasta`, `hla_reference_rna.fasta`, `alleles_table.tsv`, `alleles_features.tsv`(또는 `.bin`)를 배치한 뒤 `docker build --build-arg BASE_IMAGE=<local-ubuntu-22.04> -t fast-optitype .`를 실행하면 네트워크 없이 빌드됨.

### 방법 2: Linux 네이티브 소스 빌드

```bash
git clone https://github.com/agicict/fast_optitype.git
cd fast_optitype

# 1. C++17 바이너리 빌드
make -j"$(nproc)" all

# 2. 공식 OptiType 1.3.1 레퍼런스 다운로드 및 바이너리 인덱스 구축 (~5초)
make setup-data

# 오프라인 대안 (로컬 fred2/optitype 이미지 또는 OptiType data/ 디렉토리 활용):
#   python3 scripts/setup_reference.py --from-docker fred2/optitype --data-dir data
#   python3 scripts/setup_reference.py --from-dir /path/to/OptiType/data --data-dir data

# 3. 6종 속성 및 회귀 테스트 실행
make test
```

---

## 사용설명서

### 명령행 옵션

| 옵션 | 필수 여부 | 기본값 | 설명 |
|---|---|---|---|
| `-i, --input FQ [FQ ...]` | 필수 | — | 입력 파일 1개(SE) 또는 2개(PE): `.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`, `.sam`, `.bam`. |
| `-d, --dna` | `-d`/`-r` 택1 | — | DNA / WES / WGS 모드. |
| `-r, --rna` | `-d`/`-r` 택1 | — | RNA-seq 모드. |
| `-o, --outdir DIR` | 필수 | — | `*_result.tsv`, `*_coverage_plot.pdf` 출력 디렉토리. |
| `-b, --beta B` | 선택 | `0.009` | 동형접합 검출 beta 값 (`0.0 <= B < 0.1`). |
| `-e, --enumerate N` | 선택 | `1` | 상위 최적/차선 해 출력 개수 (`N >= 1`). |
| `-p, --prefix STR` | 선택 | 실행 시각 | 출력 파일 접두사. 미지정 시 `<outdir>/<YYYY_MM_DD_HH_MM_SS>/` 자동 생성. |
| `-v, --verbose` | 선택 | 비활성 | 단계별 실행 시간, 리드 수, CRC32 검증, ILP 로그 출력. |
| `-c, --config FILE` | 선택 | `./config.ini` | OptiType 호환 `config.ini` 경로. |
| `--threads N` | 선택(확장) | 자동 최적값 | 사용할 스레드 수 명시 지정 (`--max-cpu-pct`, `config.ini`보다 우선). |
| `--max-cpu-pct PCT` | 선택(확장) | 자동 최적값 | 최대 CPU 사용률 % (`1..100`). 미지정 시 `<=96 CPU`는 100%, `>96 CPU` HT 서버는 ~67%(192 CPU → 128). |
| `--max-ram-pct PCT` | 선택(확장) | `80.0` | 최대 RAM 사용률 % (`1..100`). 청크 크기를 RAM 예산 내로 자동 조절. |
| `--data-dir DIR` | 선택(확장) | 자동 탐색 | `dna_index.bin` / `rna_index.bin` 디렉토리 경로. |

### 실행 예시

#### 1. 네이티브 C++ 바이너리 — Paired-End WES (DNA)
```bash
./fast_optitype \
    --input /path/to/sample_R1.fastq.gz /path/to/sample_R2.fastq.gz \
    --dna \
    --beta 0.009 \
    --enumerate 1 \
    --outdir /path/to/outdir \
    --prefix sample_wes \
    --config ./config.ini \
    --data-dir ./data \
    --max-ram-pct 80 \
    --verbose
```

#### 2. Python 3 래퍼 (`OptiTypePipeline.py`) — Paired-End RNA-seq
```bash
python3 OptiTypePipeline.py \
    --input /path/to/rna_R1.fastq.gz /path/to/rna_R2.fastq.gz \
    --rna \
    --beta 0.009 \
    --enumerate 1 \
    --outdir /path/to/outdir \
    --prefix sample_rna \
    --threads 32 \
    --max-ram-pct 80 \
    --verbose
```

#### 3. Docker — 기존 `fred2/optitype` 1:1 대체 실행
```bash
docker run --rm --user "$(id -u):$(id -g)" \
    -v /path/to/fastq_dir:/data:ro \
    -v /path/to/outdir:/outdir \
    fast-optitype \
    -i /data/sample_R1.fastq.gz /data/sample_R2.fastq.gz \
    -d -o /outdir -p sample_wes -v
```

#### 4. 컨테이너 자원 제한 실행 (cgroup v1/v2 자동 감지)
```bash
# 자동으로 avail_cpus=16, threads=16, max_ram_gb=6.4 적용
docker run --rm --user "$(id -u):$(id -g)" --cpus=16 --memory=8g \
    -v /path/to/fastq_dir:/data:ro \
    -v /path/to/outdir:/outdir \
    fast-optitype \
    -i /data/rna_R1.fastq.gz /data/rna_R2.fastq.gz -r -o /outdir -p sample_rna -v
```

### 원본 OptiType 결과와의 자동 비교 검증
```bash
python3 tests/compare_outputs.py \
    --orig /path/to/orig_result.tsv \
    --fast /path/to/fast_result.tsv \
    --tol 1e-5
```

---

## 디렉토리 구조

```text
fast_optitype/
├── Dockerfile                  # 멀티스테이지 이식형 Docker 빌드
├── LICENSE                     # BSD 3-Clause 라이선스
├── Makefile                    # C++17 빌드, 레퍼런스 준비, 인덱싱, 테스트
├── OptiTypePipeline.py         # OptiType 1.3.1 호환 Python 3 표준 라이브러리 래퍼
├── README.md                   # 영문 README
├── README_ko.md                # 한국어 README
├── THIRD_PARTY_LICENSES.md     # OptiType(BSD-3-Clause), IPD-IMGT/HLA(CC BY-ND), zlib 고지
├── config.ini                  # OptiType 호환 기본 설정
├── data/
│   └── README.md               # 로컬 레퍼런스 구축 안내 (Git 미포함)
├── scripts/
│   └── setup_reference.py      # 공식 OptiType 1.3.1 레퍼런스 다운로드 및 .bin 인덱스 생성
├── src/
│   ├── aligner.cpp / .hpp      # 3단계 필터 + Unique-Tile + Window Cache + 64-bit Myers
│   ├── build_index.cpp         # FASTA/TSV -> 바이너리 인덱스 빌더
│   ├── fast_gzip.cpp / .hpp    # 병렬 추측 DEFLATE(AVX2+PCLMULQDQ) + pread FASTQ 스캐너
│   ├── ilp_solver.cpp / .hpp   # k-분해 정확 Simplex + Branch-and-Bound MILP 솔버
│   ├── main.cpp                # CLI 파서 및 cgroup/affinity 자원 자동 감지
│   ├── pairing_prune.cpp / .hpp# Paired-end 분류 및 결정론적 비트셋 가지치기
│   ├── pdf_plot.cpp / .hpp     # 4D 커버리지 행렬 + 순수 C++ 벡터 PDF 1.4 렌더러
│   ├── ref_index.cpp / .hpp    # L2 Bloom + L3 14-mer 비트셋 + 16-mer 해시 + 타일 인덱스
│   └── sam_bam.cpp / .hpp      # 네이티브 SAM & BGZF BAM 파서 (XA 태그 지원)
└── tests/
    ├── compare_outputs.py      # TSV 수치 및 대립유전자 집합 동등성 검증 도구
    └── run_property_tests.py   # 6종 속성 및 회귀 테스트 스위트
```

---

## 알려진 한계 및 문제 해결

- **레퍼런스 버전**: OptiType 1.3.1 결과 재현성을 위해 공식 OptiType 1.3.1 HLA Class I 레퍼런스(IMGT/HLA 3.14.0 기반)를 사용함.
- **다중 멤버 GZIP (`bgzip` 등)**: 병렬 추측 DEFLATE는 다중 멤버 gzip 또는 CRC32/블록 스티치 불일치를 자동 감지해 표준 순차 `zlib`으로 무손실 폴백함.
- **CPU 아키텍처**: 현재 Linux `x86-64` 대상임(`-march=x86-64 -mpopcnt` + 런타임 AVX2/PCLMULQDQ 분기).
- **네트워크 스토리지(NFS/GlusterFS)**: Cold 캐시 wall-clock은 스토리지 네트워크 대역폭이 물리적 하한으로 작용함. 최대 속도를 위해서는 로컬 NVMe 또는 `/dev/shm` 활용을 권장함.

---

## 라이선스 및 제3자 고지

- `fast_optitype` 자체 소스 코드는 **BSD 3-Clause License**로 배포됨 — [LICENSE](LICENSE) 참조.
- 원본 **OptiType 1.3.1**은 **BSD 3-Clause License**, HLA 서열 원본인 **IPD-IMGT/HLA Database**는 **CC BY-ND 4.0** 라이선스를 따름. CC BY-ND 조항 준수와 저장소 경량화를 위해 변형 서열 데이터 및 바이너리 인덱스는 GitHub에 포함하지 않으며, 사용자가 `scripts/setup_reference.py`로 공식 원본에서 직접 내려받아 로컬 인덱싱함. 자세한 고지는 [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) 참조.

---

## 인용 (Citation)

`fast_optitype`를 연구에 활용하는 경우 원본 **OptiType** 논문과 **IPD-IMGT/HLA Database**를 함께 인용하고 본 구현체를 명시해 주시기 바람:

1. **OptiType**: Szolek A, Schubert B, Mohr C, Sturm M, Feldhahn M, Kohlbacher O (2014). *OptiType: precision HLA typing from next-generation sequencing data.* Bioinformatics, 30(23):3310–3316. https://doi.org/10.1093/bioinformatics/btu548
2. **IPD-IMGT/HLA**: Barker DJ, Maccari G, Georgiou X, Cooper MA, Flicek P, Robinson J, Marsh SGE (2023). *The IPD-IMGT/HLA database.* Nucleic Acids Research, 51(D1):D1053–D1060. https://doi.org/10.1093/nar/gkac1011
3. **fast_optitype**: OptiType 1.3.1 Clean-Room C++17 고속 재구현 (`Gemini4 Neon-xhigh` 기반 개발).
