# Pipeline to analyze test data

1. Download the *GridTools* and make it available
```
    git clone https://github.com/biz007/gridtools.git
    cp gridtools/gridtools/GridTools.py ~/bin/GridTools.py
    cd gridtools/pipeline/
```

2. Download genome and gene annotation
```
    mkdir genome && cd genome
    wget -v ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M19/GRCm38.primary_assembly.genome.fa.gz
    wget -v ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M19/gencode.vM19.annotation.gtf.gz
    cd ..
```

3. Add the GRID-seq reads

    The test dataset used in the protocol (`gridseq.test10M.raw.fq.gz`, formerly at `http://fugenome.ucsd.edu/gridseq/datasets/`) is no longer online, and no copy of it is available. Link your own GRID-seq reads (gzipped *FASTQ*) as `data/test.fq.gz`:
```
    mkdir data && cd data
    ln -s /path/to/your/gridseq.fq.gz test.fq.gz
    cd ..
```

4. Setup *conda* environment and install required packages
```
    conda create -n grid -c conda-forge -c bioconda bwa samtools cutadapt numpy pandas pysam h5py snakemake
```

5. Run the pipeline
```
    conda activate grid
    snakemake -s Snakefile.py --cores all
```

