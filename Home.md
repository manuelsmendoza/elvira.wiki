
Sea slugs from the superorder Sacoglossa can sequester functional
chloroplast through feeding and keep them photosynthetically active
inside their digestive tubules (de Vries, Christa, and Gould 2014). A
small polyphyletic group of sacoglossan species can maintain the stolen
plastids ([kleptoplasts](https://en.wikipedia.org/wiki/Kleptoplasty))
functional for more than a month (Händeler et al. 2009). Despite an
extensive research record (de Vries et al. 2014), some questions remain
unveiled: How are the plastids recognised from the other components of
prey’s cells? Why do the sea slugs remain alive after weeks of
starvation if the photosynthates are not essential? Even if the ability
to sequester the plastids has multiple independent origins along the
evolution, can we find orthologs related to the time while the plastids
remain active?

We tried to answer to the three questions made above, sequencing a novel
transcriptome from a cosmopolitan species present along the European
Atlantic shore, [*Elysia viridis* (Montagu,
1804)](https://www.marinespecies.org/aphia.php?p=taxdetails&id=139686)
(Jensen 2007) and comparing it with other species of sea slugs. The
sample collection and the methodology used to find the answers are
described below. Although we reported new results, we are sure to
further studies will be required to find a clear answer to the questions
due to the limitations of our study: the limited number of samples, low
quality of biological material that can compromise the subsequent
computational analysis, and fragmented transcriptome of reference.

# Transcriptome analysis pipeline

**STEP 0**: Create the conda environment. In our analysis we used
`miniconda3 v4.11.0`. This analysis was done using a high-performance
computer ([CESGA Finisterrae
II](https://www.cesga.es/en/infrastructures/computing/)) using the queue
system [SLURM](https://slurm.schedmd.com/documentation.html), so we
added some SLURM-specific options in the different chunks.

``` bash
# Crete the environment
conda create --yes --name elvira_env

# Add the channels to the list to download the required tools
conda config --add channels conda-forge 
conda config --add channels bioconda
conda config --add channels r

# Install all the tools required for the analysis
conda install --yes --name elvira_env python=3 r-base=4 fastp trinity transrate transdecoder busco blast hmmer fastqc r-fastqcr r-tidyverse r-devtools bioconductor-biostrings
```

**STEP 1**: Reads quality assessment. We checked the qualiyto of our
reads using the modules analysed by
[FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc).

``` bash
# Reads quality assessment 
fastqc \
  --extract \
  --nogroup \
  --threads $SLURM_NTASKS \
  --outdir qc_dir \
  sample_1.fq.gz sample_2.fq.gz  
```

**STEP 2**: Reads trimming using fastp (Chen et al. 2018). We removed
remaining sequencing adapters (detected by reads-pairs overlapping),
poly-X tails (we did not allow more than 15bp consecutive position with
the nucleotide), and low complexity reads (reads with many repetitions).
After we trimmed the low-quality positions, requiring a mean quality of
30 phred-score and more than 75% of positions had to pass this threshold
too. The final length required after trimming was 70bp.

``` bash
# Reads quality control
fastp \
  --thread $SLURM_NTASKS \
  --in1 sample_1.fq.gz \
  --in2 sample_2.fq.gz \
  --out1 sample_1.trim.fq.gz \
  --out2 sample_2.trim.fq.gz \
  --json sample.trim.json\
  --html sample.trim.html \
  --detect_adapter_for_pe \
  --low_complexity_filter \
  --complexity_threshold 50 \
  --cut_right \
  --cut_window_size 10 \
  --cut_mean_quality 30 \
  --qualified_quality_phred 30 \
  --unqualified_percent_limit 25 \
  --average_qual 30 \
  --length_required 70 \
  --correction \
  --overrepresentation_analysis \
  --overrepresentation_sampling 5
```

**STEP 3**: Transcriptome *de novo* assembly. We used the clean reads
obtained in the previous step to reconstruct the transcripts using
Trinity (Grabherr et al. 2011; Haas et al. 2013).

``` bash
# Transcriptome assembly
Trinity \
  --CPU $SLURM_NTASKS \
  --max_memory 64G \
  --seqType fq \
  --min_contig_length 300 \
  --KMER_SIZE 20 \
  --min_glue 10 \
  --min_per_id_same_path 84 \
  --max_diffs_same_path 16 \
  --left sample_1.trim.fq.gz \
  --right sample_2.trim.fq.gz \
  --output sample-Trinity \
  --full_cleanup
```

**STEP 4**: Transcriptome assembly evaluation. We checked the number of
mollucan orthologs assembled using BUSCO (Manni, Berkeley, Seppey,
Simão, et al. 2021; Manni, Berkeley, Seppey, and Zdobnov 2021)
(transcriptome completeness); and we check the number of transcripts
that were assembled correctly using (Smith-Unna et al. 2016)
(transcriptome correctness).

``` bash
# Check the transcriptome completeness 
busco \
  --force \
  --cpu $SLURM_NTASKS \
  --evalue 1e-6 \
  --in sample_transcripts.fna \
  --out mollusca_ort \
  --mode transcriptome \
  --lineage_dataset mollusca_odb10  

# Check the transcriptome correctness 
transrate \
  --threads $SLURM_NTASKS \
  --assembly sample_transcripts.fna \
  --left sample_1.trim.fq.gz \
  --right sample_1.trim.fq.gz \
  --output sample_cor
```

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-chen2018fastp" class="csl-entry">

Chen, Shifu, Yanqing Zhou, Yaru Chen, and Jia Gu. 2018. “Fastp: An
Ultra-Fast All-in-One FASTQ Preprocessor.” *Bioinformatics* 34 (17):
i884–90.

</div>

<div id="ref-deVries2014plastid" class="csl-entry">

de Vries, Jan, Gregor Christa, and Sven B Gould. 2014. “Plastid Survival
in the Cytosol of Animal Cells.” *Trends in Plant Science* 19 (6):
347–50.

</div>

<div id="ref-deVries2014guide" class="csl-entry">

de Vries, Jan, Cessa Rauch, Gregor Christa, and Sven B Gould. 2014. “A
Sea Slug’s Guide to Plastid Symbiosis.” *Acta Societatis Botanicorum
Poloniae* 83 (4).

</div>

<div id="ref-grabherr2011Trinity" class="csl-entry">

Grabherr, Manfred G, Brian J Haas, Moran Yassour, Joshua Z Levin, Dawn A
Thompson, Ido Amit, Xian Adiconis, et al. 2011. “Full-Length
Transcriptome Assembly from RNA-Seq Data Without a Reference Genome.”
*Nature Biotechnology* 29 (7): 644–52.

</div>

<div id="ref-haas2013Trinity" class="csl-entry">

Haas, Brian J, Alexie Papanicolaou, Moran Yassour, Manfred Grabherr,
Philip D Blood, Joshua Bowden, Matthew Brian Couger, et al. 2013. “De
Novo Transcript Sequence Reconstruction from RNA-Seq Using the Trinity
Platform for Reference Generation and Analysis.” *Nature Protocols* 8
(8): 1494–1512.

</div>

<div id="ref-handeler2009functional" class="csl-entry">

Händeler, Katharina, Yvonne P Grzymbowski, Patrick J Krug, and Heike
Wägele. 2009. “Functional Chloroplasts in Metazoan Cells-a Unique
Evolutionary Strategy in Animal Life.” *Frontiers in Zoology* 6 (1):
1–18.

</div>

<div id="ref-jensen2007biogeography" class="csl-entry">

Jensen, Kathe R. 2007. “Biogeography of the Sacoglossa (Mollusca,
Opisthobranchia).” *Bonner Zoologische Beiträge* 55 (3/4): 255–81.

</div>

<div id="ref-manni2021busco" class="csl-entry">

Manni, Mosè, Matthew R Berkeley, Mathieu Seppey, Felipe A Simão, and
Evgeny M Zdobnov. 2021. “BUSCO Update: Novel and Streamlined Workflows
Along with Broader and Deeper Phylogenetic Coverage for Scoring of
Eukaryotic, Prokaryotic, and Viral Genomes.” *Molecular Biology and
Evolution* 38 (10): 4647–54.

</div>

<div id="ref-manni2021busco_2" class="csl-entry">

Manni, Mosè, Matthew R Berkeley, Mathieu Seppey, and Evgeny M Zdobnov.
2021. “BUSCO: Assessing Genomic Data Quality and Beyond.” *Current
Protocols* 1 (12): e323.

</div>

<div id="ref-smith2016transrate" class="csl-entry">

Smith-Unna, Richard, Chris Boursnell, Rob Patro, Julian M Hibberd, and
Steven Kelly. 2016. “TransRate: Reference-Free Quality Assessment of de
Novo Transcriptome Assemblies.” *Genome Research* 26 (8): 1134–44.

</div>

</div>
