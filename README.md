# Gencode parsers, filters, etc.

## canonical_enst_from_gencode_gtf.pl

### Quick Start

<pre>
Usage: canonical_enst_from_gencode_gtf.pl analyzed_version.gtf [future_version.gtf]
  Options:
    --print-all     print all transcripts, not just the most-canonical

  If future_version.gtf is provided, information from the future, newer,
  version of Gencode is used to replace information present in the older
  version used for the original analysis.

  If the original version of Gencode used for analysis is <= v37,
  it is recommended to use Gencode v38 as the future version, since
  the important Ensembl_canonical tag was added in v38, as well as
  improved APPRIS and MANE annotations.
</pre>

### Background

MAF file generation requires selecting a single reference transcript to use
when translating genomic mutations into amino acids.  Traditionally, the
longest transcript has often been used, which isn't an unreasonable guess in
absence of any other supporting information.  Unfortunately, the longest
transcript is often <b><i>NOT</b></i> observed as the most abundant protein,
and may not even be observed at all.  Gencode adds several tags related to
the "goodness" of a transcript, which I will refer to generally as related to
"canonicality".  A weighted sum of these tags can, thus, be used to score each
transcript in order to predict and select the most canonical transcript.
See also
[APPRIS' discussion](https://apprisws.bioinfo.cnio.es/appris_mane_matches/).

### Methods
Protein sequences in FASTA format were downloaded for human UniProt version
2021_04, removing all sequences annotated as fragments.  This human proteome
was in-silico tryptic digested with EMBOSS (pepdigest -menu 1 -mono -unfavoured
-overlap 1), then filtered to keep only peptides of length 6-60, to generate a
peptide search library.  PeptideAtlas 2020-1 was downloaded and used to
generate a list of tryptic peptides observed in at least 2 experiments (after
discarding experiments where combinations of digest enzymes were used).
Gencode v39 h38 was used to annotate ENSEMBL transcripts with canonicality
tags.  UniProt sequences were then annotated with Gencode canonicality tags
using the UniProt --> ENST mappings present in HUMAN_9606_idmapping.dat, as
well as to flag which UniProt accessions are present in the SwissProt subset
(another useful metric of canonicality).  Peptides were then annotated with the
canonicality tags of their parent proteins.  Where peptides were annoated with
multiple levels of evidence from the same source (APPRIS, MANE), whether due to
multiple ENST transcripts mapped per UniProt accession or multiple potential
UniProt accessions per peptide, only the strongest level of evidence was kept
within-source (such as MANE_Select over MANE_Plus_Clinical,
appris_principal_2 over appris_alternative_1).

Due to their similarity in observed peptide predictive power, APPRIS primary
levels 1-4 were merged together into a single appris_pri_1-4 group for the
purposes of weight training.  Log-odds scores for each abbreviated tag
(appris_pri_1-4, appris_pri_5, appris_alt_1, appris_alt_2, basic, ccds,
ens_canon, mane_sel, mane_clin, swissprot) were calculated using the
conditional probablities that tryptic digest peptides annotated with a given
tag were or were not oberved in the filtered PeptideAtlas:

<pre>
log2(A * (#tryptic in PeptideAtlas with tag / #peptides in total tryptic with tag) /
         (#tryptic in PeptideAtlas w/o  tag / #peptides in total tryptic w/o  tag))
</pre>

where A (~5.779874247) was chosen so that the lowest-scoring tag (apris_alt_2)
equals 1.  Scores were further scaled so that the maximum-scoring combination
of tags equals 10000, then rounded to the nearest integer.  Grouped APPRIS tags
(appris_pri_1, appris_pri_2, appris_pri_3, appris_pri_4) were then sub-ranked
by adding (0.4, 0.3, 0.2, 0.1) to them, respectively.  This yielded final tag
weights of:

<pre>
basic        =  2068
swissprot    =  1729    # Gencode doesn't have this
ens_canon    =  1627    # only in Gencode >= v38
ccds         =  1597
appris_pri_1 =  1507.4
appris_pri_2 =  1507.3
appris_pri_3 =  1507.2
appris_pri_4 =  1507.1  # longest CDS
mane_sel     =  1472
appris_pri_5 =   679    # longest transcript
appris_alt_1 =   651
mane_clin    =   372
appris_alt_2 =   300    # lowest observed combined score
</pre>

The Ensembl_canonical tag does not exist in Gencode versions <= 37.
Genome analyses performed on Gencode versions earlier than v38 are, thus,
missing an important source of canonicality information, as well as some large
improvements to APPRIS and MANE tag assignments.  If a future version of
Gencode is specified in addition to the original version being analyzed,
transcript tag annotations from the future version are used instead of the
tag annotations from the original, older, version.  If a future version is
provided, and a transcript is not present in the future version, that
transcript is assumed to be "retired" and its various scores and cds/exon
lengths are divided by 1000 to penalize them within each sorting criterion.
<BR>

For each Gencode gene (ENSG), the transcripts (ENSTs) are then sorted using
the following rules, with successive rules used to break ties in preceding
rules:

<pre>
1. Transcripts that trigger ANNOVAR protein translation bug last
   (cds_start_NF tag + first encountered codon not frame 0)
2. Highest sum of canonicality tag weights first
3. TEC and non-transcribed pseudogenes last
4. Longest proteins    first (sum of CDS lengths)
5. Longest transcripts first (sum of exon lengths)
6. Remaining assumed-retired transcripts last
7. Alphanumerically by transcript identifier
</pre>

The first-sorted transcript is then chosen as canonical.
<BR>

Note that, for now, only Gencode-provided tags are used in this script
(no UniProt-derived swissprot tags).  The lack of swissprot tags should
generally have little negative impact on the selection of the most-canonical
Gencode transcripts, since most of the chosen canonical transcripts have
overwhelming agreement of the other tags compared to less-canonical splice
variants.  SwissProt is generally most useful for selecting the most-canonical
UniProt accession, due to the somewhat inexact nature of the UniProt transcript
mappings.  SwissProt isn't needed to break ties in Gencode transcripts as much
as it is for breaking ties in UniProt accessions.  The somewhat inexact nature
of the UniProt transcript mappings may also add some uncertainty to swissprot
tags assigned to transcripts, so I think it best to just not take SwissProt
into account at all for this application.  However, I am still including it in
the weights lookup table for potential use in other applications.



## filter_gtf_gencode_subset.pl

### Quick Start

<pre>
Usage: filter_gtf_gencode_subset.pl [options] unfiltered.gtf > filtered.gtf
  Options:
    --filter-minimal     only remove out-of-frame cds_start_NF transcripts
    --filter-more        only keep the "best" transcripts (default)

  Default (--filter-more) filtering removes:
    out-of-frame cds_start_NF transcripts
    non-transcribed pseudogenes
    TEC (to be experimentally confirmed) genes/transcripts
    transcripts not tagged with any of the following:
      appris, basic, CCDS, Ensembl_canonical, MANE

  Reasoning:
    Out-of-frame cds_start_NF trigger ANNOVAR translation bugs.
    Non-transcribed pseudogenes shouldn't be generating any transcripts.
    TEC are generally hypothetical, and may not have much evidence.
    Keep remaining transcripts tagged with any indicator of "best-ness".

    The idea is that removing less-likely to be expressed transcript models
    from consideration could, potentially, result in more accurate quantitation
    of the remaining, most-likely to be expressed, transcripts.  It should
    also help with FDR calculations, since N shouldn't be as inflated with
    non-existent genes/transcripts.
</pre>



## maf2spreadsheet.pl

### Quick Start

<pre>
Usage: maf2spreadsheet.pl [options] maf_file.maf [samples_to_keep.txt] > spreadsheet.txt
   Options:
      --cdna            do not translate cdna mutations
      --protein         translate cdna mutations   (default)

      --silent          include silent/synonymous mutations
      --silent-only     output *only* silent/synonymous mutations
      --no-silent       skip silent mutations      (default)
      --no-silent-only  disable --silent-only      (default)

      --freq            append allele (count, frequency)
      --no-freq         no allelle count/frequency (default)

      --output-table    output filtered maf file as table, rather than 2D grid

   cDNA _abbreviations:
      fs_del            frameshift deletion
      fs_ins            frameshift insertion
      fs_sub            frameshift substitution
      nfs_del           non-frameshift deletion
      nfs_ins           non-frameshift insertion
      nfs_sub           non-frameshift substitution
      ns                non-synonymous SNV
      splice            splice site
      stopgain          stop codon gain
      stoploss          stop codon loss
      syn               synonymous SNV
</pre>



## parse_gtf.pl

### Quick Start

<pre>
Usage: program.pl gtf_file.gtf > tab_delimited_spreadsheet.txt
</pre>
