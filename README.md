# GridTools

**GridTools** is a set of tools designed for analyzing GRID-seq data that genome-wide captures RNA-chromatin interactions.

# Install
**GridTools** 1.3 runs on *Python* 3.10 or newer. It was tested with *Python* 3.14 (numpy 2.5.5, pandas 3.1.2, h5py 3.16.0, pysam 0.24.1) and with *Python* 3.10 (numpy 1.23.5, pandas 1.5.3, h5py 3.7.0, pysam 0.21.0). The pipeline in `pipeline/Snakefile.py` was checked with Snakemake 9.27.2.

GridTools 1.1, the version used in the Nature Protocols paper, is tagged [`v1.1`](https://github.com/biz007/gridtools/tree/v1.1). It was developed in *Python* 3.6, and needs h5py 2.x and a pandas version older than 3.

## Requirements
We recommend using *conda* package manager (https://conda.io/miniconda.html) to install required bioinformatics tools and packages in *Bioconda* (https://bioconda.github.io/). And install `bwa`, `samtools`, `cutadapt`, `numpy`, `pandas`, `pysam`, `h5py` and `snakemake`:
```
conda create -n grid -c conda-forge -c bioconda bwa samtools cutadapt numpy pandas pysam h5py snakemake
conda activate grid
```


## Installing
**GridTools** is ready to use without any further setups in install. 
```
cp gridtools/GridTools.py ~/bin
chmod +x ~/bin/GridTools.py 
```
or, from the top folder of this repository, `pip install .` installs `GridTools.py` and its Python requirements.

# Usage
```
GridTools.py [-h] [--version] {matefq,evaluate,RNA,DNA,matrix,model,stats} ...
```

There are 7 sub-commands designed for specific functions.

sub-command|function
---|---
**matefq**|parse *BAM* file that mapped to GRID-seq linker to RNA-DNA mate in interleaved *FASTQ* file.
**evaluate**|evaluate the RNA-DNA mates quality and quantity from the *BAM* file mapped to the genome.
**RNA**|identify chromatin-enriched RNAs.
**DNA**|identify RNA-enriched chromatin regions in background (trans) and foreground (cis).
**matrix**|calculate the RNA-chromatin interaction matrix.
**model**|model the network of enhancer-promoter proximity.
**stats**|statistics of GRID-seq data.

## matefq
```
GridTools.py matefq [-h] -o HDF5 [-l MINLEN] [-n READNAME] bam
```
parse *BAM* file that mapped to GRID-seq linker to RNA-DNA mate in interleaved *FASTQ* file.

arguments|option|description
---|---|---
`bam`|required|*BAM* file mapped to the GRID-seq Linker.
`-o/--hdf5 HDF5`|required|output mapping information to *HDF5*.
`-l/--minlen MINLEN`|optional|filter RNA-DNA mates with both RNA and DNA length >= MINLEN [default: 19].
`-n/--readname READNAME`|optional|rename the prefix of each read [default: no change].

## evaluate
```
GridTools.py evaluate [-h] -o HDF5 [-k BINK] [-m WINM] -g GTF bam
```
evaluate the RNA-DNA mates quality and quantity from the *BAM* file mapped to the genome.

arguments|option|description
---|---|---
`bam`|required|*BAM* file mapped to the genome.
`-o/--hdf5 HDF5`|required|update the *HDF5* file written by `matefq`.
`-g/--gtf GTF`|required|gene annotation in *GTF* format.
`-k/--bink BINK`|optional|bin size (kb) of the genome, a whole number of at least 1 [default: 10 kb].
`-m/--winm WINM`|optional|moving window for smoothing in bins, a whole number of at least 1 [default: 10].

## RNA
```
GridTools.py RNA [-h] [-e EXPRS] [-s SCOPE] hdf5
```
identify chromatin-enriched RNAs and evaluate the gene expression levels as well as interaction scopes.

arguments|option|description
---|---|---
`hdf5`|required|*HDF5* file with mapping information evaluated by *GridTools*.
`-e/--exprs EXPRS`|optional|output file for the gene expression [default: print to the screen].
`-s/--scope SCOPE`|optional|output file for the RNA interaction scope [default: None].

## DNA
```
GridTools.py DNA [-h] hdf5
```
identify RNA-enriched chromatin regions in background (trans) and foreground (cis). In the output, `Bin` is the start position of the bin in bp.

arguments|option|description
---|---|---
`hdf5`|required|*HDF5* file with mapping information evaluated by *GridTools*.


## stats
```
GridTools.py stats [-h] -p PREFIX [-b] [-c] [-l] [-r] hdf5
```
statistics of GRID-seq data.

arguments|option|description
---|---|---
`hdf5`|required|*HDF5* file with mapping information evaluated by *GridTools*.
`-p/--prefix PREFIX`|required|prefix of output file names.
`-b/--bases`|optional|if output the summary of base-position information for RNA, Linker and DNA [default: No].
`-c/--counts`|optional|if output the summary of mapping information in read counts [default: No].
`-l/--lengths`|optional|if output the distribution of sequence length for RNA, Linker and DNA [default: No].
`-r/--resolution`|optional|if output the resolution information of the library [default: No].


## matrix
```
GridTools.py matrix [-h] [-k RPK] [-x DRPK] hdf5
```
calculate the RNA-chromatin interaction matrix. In the output, `Bin` is the start position of the bin in bp.

arguments|option|description
---|---|---
`hdf5`|required|*HDF5* file with mapping information evaluated by *GridTools*.
`-k/--rpk RPK`|optional|cutoff of RNA reads per kilobase in the gene body. [default: 100]
`-x/--drpk DRPK`|optional|cutoff of DNA reads per kilobase at the maximum bin [default: 10].


## model
```
GridTools.py model [-h] [-k RPK] [-x DRPK] -e ELEBED [-z ZSCORE] hdf5
```
model the network of enhancer-promoter proximity. The *BED* file is tab-separated, without a header, with chromosome, start and end in the first three columns. A bin is assigned to an element when the start of the bin lies within the element; the bin size is set by `evaluate -k`.

arguments|option|description
---|---|---
`hdf5`|required|*HDF5* file with mapping information evaluated by *GridTools*.
`-e/--elebed ELEBED`|required|*BED* file of regulatory elements (eg. enhancers and promoters).
`-k/--rpk RPK`|optional|cutoff of RNA reads per kilobase in the gene body. [default: 100]
`-x/--drpk DRPK`|optional|cutoff of DNA reads per kilobase at the maximum bin [default: 10].
`-z/--zscore ZSCORE`|optional|z-score to filter the significant proximity [default:-10].


# Simple Code Example
Demo code for the GRID-seq analysis is in `pipeline/Snakefile.py`, with step-by-step instructions in `pipeline/README.md`.

The test dataset used in the protocol (`gridseq.test10M.raw.fq.gz`, formerly at `http://fugenome.ucsd.edu/gridseq/datasets/`) is no longer online, and no copy of it is available. To run the pipeline, use your own GRID-seq reads, as described in `pipeline/README.md`.

The GRID-seq data from mouse ES cells and human and fly cell lines are in the Gene Expression Omnibus under accession [GSE82312](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE82312).


# Citation
If you use GridTools, please cite:

Zhou B, Li X, Luo D, Lim DH, Zhou Y, Fu XD. GRID-seq for comprehensive analysis of global RNA–chromatin interactions. *Nature Protocols* 14, 2036–2068 (2019). https://doi.org/10.1038/s41596-019-0172-4

Li X, Zhou B, Chen L, Gou LT, Li H, Fu XD. GRID-seq reveals the global RNA–chromatin interactome. *Nature Biotechnology* 35, 940–950 (2017). https://doi.org/10.1038/nbt.3968


# Changes in version 1.3
Version 1.3 runs with current *Python* and libraries, and fixes these bugs in version 1.1:
- `matefq` and `evaluate` can write their HDF5 files with h5py 3, which opens files read-only by default.
- `evaluate` and `stats -r` work with pandas 3, and `model` with pandas 1.5 and later. `evaluate` no longer depends on how NumPy matches table columns by name (issue #3).
- `Bin` in the HDF5 file and in the `DNA` and `matrix` outputs is the start of the bin in bp, as in GridTools before December 2018. Version 1.1 reported the bin number × 1000, which equals the start in bp only for 1-kb bins (`evaluate -k 1`). `model` now matches elements to the right bins for any bin size. HDF5 files written by version 1.1 are converted when read; files written by version 1.3 need version 1.3.
- `matrix` no longer skips every tenth gene, and prints its header line once.
- `model` prints element IDs in full; version 1.1 cut them at 20 characters.
- Chromosome names longer than 10 characters and gene IDs longer than 30 characters are kept in full. Version 1.1 cut them short, which merged contigs such as `chr1_GL456210_random` and `chr1_GL456211_random`.
- `matefq` accepts reads of 100 nt or longer.
- `evaluate -k` (bin size) and `-m` (smoothing window) accept only whole numbers of at least 1. Version 1.1 also accepted 0 and negative values, and wrote results that the later steps could not use.
- `stats`, `model` and the other commands stop with a clear message when an input file, or an HDF5 table written by an earlier step, is missing (issues #4 and #5).
- `pipeline/Snakefile.py` runs with current Snakemake, aligns to the genome only after the genome index is built, and runs the QC and quantification steps only after `evaluate`.
- `setup.py` works, so `pip install .` installs GridTools.


# License
The *GridTools* is licensed under **MIT**. The detailed license terms are in the **LICENSE** file.

