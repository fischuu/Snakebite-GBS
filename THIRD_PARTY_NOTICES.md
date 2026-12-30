# Third-party notices

See "Provenance and acknowledgements" in [README.md](README.md) for how this pipeline developed.

## mg_quant

Some small helper rules, such as those for samtools and FastQC in `workflow/rules/helpers/`, are shared with `mg_quant`
(https://github.com/3d-omics/mg_quant), whose main authors according to its commit history are Jorge
Langa and Antton Alberdi. Its licence notice is reproduced here as published:

```
MIT License

Copyright (c) 2021, AUTHORS

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## GBS-SNP-CROP

`workflow/scripts/gbs_snp_crop/` has five scripts of GBS-SNP-CROP 4.0 (https://github.com/halelab/GBS-SNP-CROP), by Arthur T. O. Melo,
Radhika Bartaula and Iago Hale, licensed under the GNU General Public License v2, which is also the licence of this repository
([LICENSE](LICENSE)). Earlier versions of this pipeline changed them: step 6 is in two scripts, so that the samples and the parts of the matrix
run at the same time, and the output of some steps is different. Their paper:

> Melo ATO, Bartaula R, Hale I (2016) GBS-SNP-CROP: a reference-optional pipeline for SNP discovery and plant germplasm characterization
> using variable length, paired-end genotyping-by-sequencing data. BMC Bioinformatics 17:29. https://doi.org/10.1186/s12859-016-0879-y

## SimRAD

`workflow/scripts/digest_genome.py` cuts a genome by the rules of the R package SimRAD (https://CRAN.R-project.org/package=SimRAD), by
Olivier Lepais and Jason Weir, which the pipeline used before version 0.24. The code was written new in Python.
