# Third-Party Licenses and Attributions

`fast_optitype` is an independent clean-room C++17 reimplementation inspired by the
algorithm, mathematical ILP formulation, and CLI interface of **OptiType 1.3.1**.
It is **not affiliated with, sponsored by, or endorsed by** the original OptiType
authors or Eberhard Karls University Tübingen.

---

## 1. OptiType 1.3.1 (Upstream Reference Algorithm & Data Source)

- Repository: https://github.com/FRED-2/OptiType (tag `v1.3.1`, commit `e6c03bb`)
- Publication: Szolek A, Schubert B, Mohr C, Sturm M, Feldhahn M, Kohlbacher O (2014).
  *OptiType: precision HLA typing from next-generation sequencing data.*
  Bioinformatics, 30(23):3310-3316.
- License: **BSD 3-Clause License**

```text
Copyright (c) András Szolek, Benjamin Schubert, and Christopher Mohr -- Eberhard Karls University Tuebingen April 2014.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the {organization} nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

---

## 2. IPD-IMGT/HLA Database (HLA Reference Sequences)

- Website: https://www.ebi.ac.uk/ipd/imgt/hla/
- License: **Creative Commons Attribution-NoDerivs (CC BY-ND 4.0)**
- Publication: Barker DJ, Maccari G, Georgiou X, Cooper MA, Flicek P, Robinson J, Marsh SGE (2023).
  *The IPD-IMGT/HLA database.* Nucleic Acids Research, 51(D1):D1053-D1060.

To strictly respect the CC BY-ND 4.0 license (which restricts redistributing modified
or derived sequence data without prior permission) and GitHub's file size guidelines,
**no HLA reference FASTA, HDF5, TSV, or binary index files are bundled in this GitHub
repository**. Users fetch the official upstream OptiType 1.3.1 reference data locally
via `scripts/setup_reference.py` (or during `docker build`) and generate local indices
on their own machine.

---

## 3. zlib

- Website: https://zlib.net/
- License: **zlib License** (dynamically linked at runtime for CRC32 combining, PDF
  FlateDecode compression, BAM/BGZF decompression, and sequential gzip fallback).
