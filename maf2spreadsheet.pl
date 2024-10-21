#!/usr/bin/perl -w

# 2024-10-21:  report t_alt <= 0 as NA
# 2024-10-18:  fix nested defined() hash hallucinations
# 2024-02-21:  added optional 2nd file of samples to keep
# 2024-01-31:  add --output-table option to just dump a filtered table
# 2024-01-31:  update is_number() to not treat NaNs as numbers
# 2022-12-14:  more specific skip conflicting annotation warning messages
# 2022-12-14:  support for COSMIC CosmicCLP_MutantExport.tsv
# 2021-08-16:  un-abbreviate "sp" back to "splicing"
# 2021-08-16:  emit all mutated gene rows, whether mutations filtered or not
# 2021-07-19:  usage statement
# 2021-07-16:  add filters and command line options
# 2020-11-16:  salvage known CCLE conflicting Entrez GeneIDs

use File::Basename;
use POSIX;
use Scalar::Util qw(looks_like_number);


# Allow us to keep one of these conflicting CCLE-provided GeneIDs later.
# Otherwise, we'd automatically discard them as a bad gene annotation
# (a gene shouldn't be present on multiple chromosomes, at least one them
# must be an incorrectly annotated homolog).
$fix_hash{1163}{chr} =  1;	# chr  5 is wrong, keep chr  1 version
$fix_hash{4046}{chr} = 11;	# chr 13 is wrong, keep chr 11 eversion


sub is_number
{
    # use what Perl thinks is a number first
    # this is purely for speed, since the more complicated REGEX below should
    #  correctly handle all numeric cases
    if (looks_like_number($_[0]))
    {
        # Perl treats infinities as numbers, Excel does not.
        #
        # Perl treats NaN or NaNs, and various mixed caps, as numbers.
        # Weird that not-a-number is a number... but it is so that
        # it can do things like nan + 1 = nan, so I guess it makes sense
        #
        if ($_[0] =~ /^[-+]*(Inf|NaN)/i)
        {
            return 0;
        }
        
        return 1;
    }

    # optional + or - sign at beginning
    # then require either:
    #  a number followed by optional comma stuff, then optional decimal stuff
    #  mandatory decimal, followed by optional digits
    # then optional exponent stuff
    #
    # Perl cannot handle American comma separators within long numbers.
    # Excel does, so we have to check for it.
    # Excel doesn't handle European dot separators, at least not when it is
    #  set to the US locale (my test environment).  I am going to leave this
    #  unsupported for now.
    #
    if ($_[0] =~ /^([-+]?)([0-9]+(,[0-9]{3,})*\.?[0-9]*|\.[0-9]*)([Ee]([-+]?[0-9]+))?$/)
    {
        # current REGEX can treat '.' as a number, check for that
        if ($_[0] eq '.')
        {
            return 0;
        }
        
        return 1;
    }
    
    return 0;
}


sub cmp_mutations
{
    my $pos1 = '';
    my $pos2 = '';
    
    if ($a =~ /([0-9]+)/)
    {
        $pos1 = $1;
    }
    if ($b =~ /([0-9]+)/)
    {
        $pos2 = $1;
    }
    
    # sort AA mutations before intronic, etc.
    if ($pos1 ne '' && $pos2 eq '') { return -1; }
    if ($pos1 eq '' && $pos2 ne '') { return  1; }
    
    # sort by position
    if ($pos1 ne '' && $pos2 ne '' && $pos1 ne $pos2)
    {
        return $pos1 <=> $pos2;
    }
    
    # sort alphabetically
    return $a cmp $b;
}




# main()
$silent_flag        = 0;
$silent_only_flag   = 0;
$cdna_flag          = 0;
$protein_flag       = 1;
$freq_flag          = 0;
$count_talt_nonzero = 0;    # number of supported calls
$count_talt_zero    = 0;    # number of unsupported calls
$output_table_flag  = 0;

%seen_col_hash      = ();   # have we ever seen a real value in this col

$num_files = 0;
$bad_syntax_flag = 0;
for ($i = 0; $i < @ARGV; $i++)
{
    $field = $ARGV[$i];

    if ($field =~ /^--/)
    {
        # include silent mutations or not
        if ($field eq '--silent')
        {
            $silent_flag = 1;
        }
        elsif ($field eq '--silent-only')
        {
            $silent_flag = 1;
            $silent_only_flag = 1;
        }
        elsif ($field eq '--no-silent')
        {
            $silent_flag = 0;
            $silent_only_flag = 0;
        }
        elsif ($field eq '--no-silent-only')
        {
            $silent_only_flag = 0;
        }

        # report cdna or protein
        elsif ($field eq '--cdna')
        {
            $cdna_flag    = 1;
            $protein_flag = 0;
        }
        elsif ($field eq '--protein')
        {
            $cdna_flag    = 0;
            $protein_flag = 1;
        }

        # report cdna or protein
        elsif ($field eq '--freq')
        {
            $freq_flag    = 1;
        }
        elsif ($field eq '--no-freq')
        {
            $freq_flag    = 0;
        }
        
        elsif ($field eq '--output-table')
        {
            $output_table_flag = 1;
        }

        else
        {
            printf STDERR "ABORT -- unknown option %s\n", $field;
            $bad_syntax_flag = 1;
        }
    }
    else
    {
        if ($num_files == 0)
        {
            $filename = $field;
            $num_files++;
        }
        elsif ($num_files == 1)
        {
            $keep_filename = $field;
            $num_files++;
        }
    }
    

    if ($bad_syntax_flag)
    {
        $program_name = basename($0);
        print STDERR "Usage: $program_name [options] maf_file.maf [samples_to_keep.txt] > spreadsheet.txt\n";
        print STDERR "   Options:\n";
        print STDERR "      --cdna            do not translate cdna mutations\n";
        print STDERR "      --protein         translate cdna mutations   (default) \n";
        print STDERR "\n";
        print STDERR "      --silent          include silent/synonymous mutations\n";
        print STDERR "      --silent-only     output *only* silent/synonymous mutations\n";
        print STDERR "      --no-silent       skip silent mutations      (default)\n";
        print STDERR "      --no-silent-only  disable --silent-only      (default)\n";
        print STDERR "\n";
        print STDERR "      --freq            append allele (count, frequency)\n";
        print STDERR "      --no-freq         no allelle count/frequency (default)\n";
        print STDERR "\n";
        print STDERR "      --output-table    output filtered maf file as table, rather than 2D grid\n";
        print STDERR "\n";
        print STDERR "   cDNA _abbreviations:\n";
        print STDERR "      fs_del            frameshift deletion\n";
        print STDERR "      fs_ins            frameshift insertion\n";
        print STDERR "      fs_sub            frameshift substitution\n";
        print STDERR "      nfs_del           non-frameshift deletion\n";
        print STDERR "      nfs_ins           non-frameshift insertion\n";
        print STDERR "      nfs_sub           non-frameshift substitution\n";
        print STDERR "      ns                non-synonymous SNV\n";
        print STDERR "      splice            splice site\n";
        print STDERR "      stopgain          stop codon gain\n";
        print STDERR "      stoploss          stop codon loss\n";
        print STDERR "      syn               synonymous SNV\n";
    
        exit(1);
    }
}

# default to stdin if no filename given
if ($num_files == 0)
{
    $filename = '-';
    $num_files = 1;
}



if (defined($keep_filename))
{
    open KEEP,  "$keep_filename"  or die "can't open $keep_filename\n";

    # First row may or may not be a header row.
    # For now, add it to the keep list, since it is unlikely to be a sample
    # name if it truly is a header row.
    $row = 0;
    while(defined($line=<KEEP>))
    {
        $line =~ s/^\s+//;
        $line =~ s/\s+$//;

        if ($row =~ /[A-Za-z0-9]/)
        {
            $keep_sample_hash{$line} = $row++;
        }
    }
    close KEEP;
}


open INFILE,  "$filename"  or die "can't open $filename\n";

# skip down to header line
while(defined($line=<INFILE>))
{
    $line =~ s/[\r\n]+//g;
    $flag = 1;

    if (!($line =~ /\S/)) { $flag = 0; }
    if ($line =~ /^#/) { $flag = 0; }

    if ($flag) { last; }
}

# header line
$line =~ s/[\r\n]+//;
$line =~ s/\"//g;
@array = split /\t/, $line;
for ($i = 0; $i < @array; $i++)
{
    $array[$i] =~ s/^\s+//;
    $array[$i] =~ s/\s+$//;
    $array[$i] =~ s/\s+/ /g;
    
    if ($array[$i] =~ /[A-Za-z0-9]/)
    {
        $cmap_header_hash{$array[$i]} = $i;
#        $cmap_header_array[$i] = $array[$i];
    }
}
@header_array = @array;
#$num_headers = @array;

$sample_col   = $cmap_header_hash{'Tumor_Sample_Barcode'};
$symbol_col   = $cmap_header_hash{'Hugo_Symbol'};
$geneid_col   = $cmap_header_hash{'Entrez_Gene_Id'};
$varclass_col = $cmap_header_hash{'Variant_Classification'};
#$vartype_col  = $cmap_header_hash{'Variant_Type'};
$varprot_col  = $cmap_header_hash{'Protein_Change'};
$varcdna_col  = $cmap_header_hash{'cDNA_Change'};
$refseq_col   = $cmap_header_hash{'Refseq_prot_Id'};
$chr_col      = $cmap_header_hash{'Chromosome'};
$strand_col   = $cmap_header_hash{'Strand'};
$exon_col     = $cmap_header_hash{'Exon_Number'};
$tdepth_col   = $cmap_header_hash{'t_depth'};
$talt_col     = $cmap_header_hash{'t_alt_count'};


# support for TCGA (colon) maf files
if (!defined($varprot_col))
{
    $varprot_col  = $cmap_header_hash{'AAChange'};
}
if (!defined($varcdna_col))
{
    $varcdna_col  = $cmap_header_hash{'ChromChange'};
}
if (!defined($refseq_col))
{
    $refseq_col  = $cmap_header_hash{'Transcript_Id'};
}


# CCLE
if (!defined($refseq_col))
{
    $refseq_col  = $cmap_header_hash{'Annotation_Transcript'};
}


# support for other MAF files
if (!defined($varprot_col))
{
    $varprot_col  = $cmap_header_hash{'HGVSp_Short'};
}
if (!defined($varcdna_col))
{
    $varcdna_col  = $cmap_header_hash{'HGVSc'};
}
if (!defined($refseq_col))
{
    $refseq_col  = $cmap_header_hash{'Transcript_ID'};
}


# COSMIC mutation tsv file
if (!defined($sample_col))
{
    # $sample_col = $cmap_header_hash{'ID_sample'};

    $sample_col = $cmap_header_hash{'Sample name'};
}
if (!defined($symbol_col))
{
    $symbol_col = $cmap_header_hash{'Gene name'};
}
if (!defined($geneid_col))
{
    $geneid_col = $cmap_header_hash{'HGNC ID'};
}
if (!defined($varclass_col))
{
    $varclass_col = $cmap_header_hash{'Mutation Description'};
}
if (!defined($varprot_col))
{
    $varprot_col = $cmap_header_hash{'Mutation AA'};
}
if (!defined($varcdna_col))
{
    $varcdna_col = $cmap_header_hash{'Mutation CDS'};
}
if (!defined($refseq_col))
{
    $refseq_col = $cmap_header_hash{'Accession Number'};
}
if (!defined($chr_col))
{
    # NOTE -- contains both chr and position CHR:START-END
    $chr_col = $cmap_header_hash{'Mutation genome position'};
}
if (!defined($strand_col))
{
    $strand_col = $cmap_header_hash{'strand'};
}

# whether or not the GeneID is an Entrez GeneID (for CCLE conflict checking)
$geneid_type = 'Entrez';
if ($array[$geneid_col] =~ /entrez/i)
{
    $geneid_type = 'Entrez';
}
if ($array[$geneid_col] =~ /HGNC/i)
{
    $geneid_type = 'HGNC';
}


if (!defined($sample_col))
{
    die "ERROR -- Tumor_Sample_Barcode column not found in $filename\n";
}
if (!defined($symbol_col))
{
    die "ERROR -- Hugo_Symbol column not found in $filename\n";
}
if (!defined($geneid_col))
{
    die "ERROR -- Entrez_Gene_Id column not found in $filename\n";
}
if (!defined($varclass_col))
{
    die "ERROR -- Variant_Classification column not found in $filename\n";
}
#if (!defined($vartype_col))
#{
#    die "ERROR -- Variant_Type column not found in $filename\n";
#}
if (!defined($varprot_col))
{
    die "ERROR -- Protein_Change column not found in $filename\n";
}
if (!defined($varcdna_col))
{
    die "ERROR -- cDNA_Change column not found in $filename\n";
}
if (!defined($refseq_col))
{
    die "ERROR -- Refseq_prot_Id column not found in $filename\n";
}
if (!defined($chr_col))
{
    die "ERROR -- Chromosome column not found in $filename\n";
}
if (!defined($strand_col))
{
    die "ERROR -- Strand column not found in $filename\n";
}


%geneid_sanity_hash = ();


# Read in data
$row_kept = 0;
while(defined($line=<INFILE>))
{
    # skip blank lines
    if (!($line =~ /[A-Za-z0-9]/))
    {
        next;
    }

    $line =~ s/[\r\n]+//g;
    $line =~ s/\"//g;

    @array = split /\t/, $line;
    
    for ($i = 0; $i < @array; $i++)
    {
        $array[$i] =~ s/^\s+//;
        $array[$i] =~ s/\s+$//;
        $array[$i] =~ s/\s+/ /g;
        
        if (!($array[$i] =~ /\S/))
        {
            $array[$i] = '';
        }
        
        # replace NA with blank
        if ($array[$i] =~ /^N\/*A$/i)
        {
            $array[$i] = '';
        }
    }
    
    $sample   = $array[$sample_col];
    $symbol   = $array[$symbol_col];
    $geneid   = $array[$geneid_col];
    $varclass = $array[$varclass_col];
#    $vartype  = $array[$vartype_col];
    $varprot  = $array[$varprot_col];
    $varcdna  = $array[$varcdna_col];
    $refseq   = $array[$refseq_col];
    $chr      = $array[$chr_col];
    $strand   = $array[$strand_col];


    # skip any samples we aren't keeping
    if (defined($keep_filename) && !defined($keep_sample_hash{$sample}))
    {
        next;
    }

    
    # strip position from COSMIC
    $chr =~ s/:.*//;
    
    $exon = '';
    if (defined($exon_col))
    {
        $exon = $array[$exon_col];
    }
    
    # some MAF files use 0 to indicate blank
    if ($refseq eq '0')
    {
        $refseq = '---';
    }
    if ($varclass eq '0')
    {
        $varclass = '';
    }

    # blank COSMIC unknowns
    if (lc $varclass eq 'unknown')
    {
        $varclass = '';
    }
    if ($varprot eq 'p.?')
    {
        $varprot  = '';
    }
    
    # HACK -- Entrez_Gene_Id is bogus / missing / invalid
    # we have no choice but to use the non-unique symbol instead ...
    if (!($geneid =~ /[0-9]/) || $geneid eq '0')
    {
        $geneid = $symbol;
    }
    
    # skip COSMIC rows from alternative transcripts
    if ($symbol =~ /_ENST[0-9]+$/)
    {
        next;
    }
    # skip rows with unknown or invalid looking symbols
    if ($symbol eq '' || $symbol =~ /Unknown/i ||
        !($symbol =~ /[A-Za-z0-9]/))
    {
        next;
    }
    
    # skip known bad rows in CCLE maf file
    if ($geneid_type eq 'Entrez' &&
        defined($fix_hash{$geneid}) && $chr ne $fix_hash{$geneid}{chr})
    {
        # only print the warning once
        if (!(defined($seen_bad_hash{$geneid}) &&
              defined($seen_bad_hash{$geneid}{$chr})))
        {
            printf STDERR "WARNING -- skipping known conflict:  %s|chr%s|%s|%s\n",
                $geneid, $chr, $symbol, $refseq;
        }
            
        $seen_bad_hash{$geneid}{$chr} = 1;

        next;
    }
    
    # bookkeeping for sanity/error checking later
    if ($chr ne '')
    {
        $geneid_sanity_hash{$geneid}{chr}{$chr}       = 1;
    }
    if ($strand ne '')
    {
        $geneid_sanity_hash{$geneid}{strand}{$strand} = 1;
    }

    if ($symbol =~ /[A-Za-z0-9]/ &&
        ($varclass =~ /[A-Za-z]/ ||
         $varprot  =~ /[A-Za-z]/ ||
         $varcdna  =~ /[A-Za-z]/))
    {
        $seen_geneid_ok_hash{$geneid} = 1;
    }

    # store geneid annotation
    if ($symbol =~ /[A-Za-z0-9]/)
    {
        $geneid_to_symbol_hash{$geneid} = $symbol;

        $geneid_sanity_hash{$geneid}{symbol}{$symbol} = 1;
    }
    if ($refseq =~ /[A-Za-z0-9]/)
    {
        $geneid_to_refseq_hash{$geneid}{$refseq} = 1;
    }


    # example barcode TCGA-05-4244-01A-01D-1105-08
    # portion         TCGA-05-4244-01A-01
    # analyte         TCGA-05-4244-01A-01D
    #
    # we want to discard all W analytes, as they are whole-genome-amplified
    # we also want to store at the portion level, rather than full barcode,
    # as some samples could have been assayed multiple times
    #
    $type = 'X';
    if ($sample =~ /^TCGA-/)
    {
        $portion = substr $sample, 0, 19;
        $analyte = substr $sample, 0, 20;
        
        $sample = $portion;
        $type   = substr $analyte, 19, 1;
    }


    # skip mutations outside of coding sequence
    $ok_flag = 0;


    # potentially keep anything with a mutation
    if ($varclass =~ /[A-Za-z]/ ||
        $varprot  =~ /[A-Za-z]/ ||
        $varcdna  =~ /[A-Za-z]/)
    {
        # include silent mutations if requested
        if ($silent_flag)
        {
            $ok_flag = 1;
        }
        # exclude silent mutations
        else
        {
            if (!($varclass =~ /(^silent|\ssilent$)/i) &&
                !($varclass =~ /(^synonymous|\ssynonymous$)/i))
            {
                $ok_flag = 1;
            }
        }
    }

    ## these should all be caught by the [A-Za-z] condition above
    #
    ## some have blank varprot when they shouldn't...
    # if ($varclass =~ /^Start_Codon/)              { $ok_flag = 1; }
    # if ($varclass =~ /^Stop_Codon/)               { $ok_flag = 1; }
    # if ($varclass =~ /^Splice_Site/)              { $ok_flag = 1; }
    # if ($varclass =~ /^De_novo_Start_InFrame/)    { $ok_flag = 1; }
    # if ($varclass =~ /^De_novo_Start_OutOfFrame/) { $ok_flag = 1; }

    ## no varprot listed, but still alters the protein sequence
    # if ($varclass =~ /^splicing/)                 { $ok_flag = 1; }
    # if ($varclass =~ /frameshift/)                { $ok_flag = 1; }


    # include *only* silent mutations, if requested
    if ($silent_only_flag)
    {
        if (!($varclass =~ /^silent/i) &&
            !($varclass =~ /^synonymous/i))
        {
            $ok_flag = 0;
        }
    }

    # fill mutation in with *something* if missing
    if ($protein_flag)
    {
        $mutation = $varprot;
        if (!($mutation =~ /[A-Za-z]/))
        {
            $mutation = $varcdna;
        }
        if (!($mutation =~ /[A-Za-z]/))
        {
            $mutation = $varclass;
        }
    }
    if ($cdna_flag)
    {
        $mutation = $varcdna;
        if (!($mutation =~ /[A-Za-z]/))
        {
            $mutation = $varprot;
        }
        if (!($mutation =~ /[A-Za-z]/))
        {
            $mutation = $varclass;
        }
    }
    
    
    # if *STILL* no mutation information, then skip it
    # some MAF files use 0 to mean blank, so don't check for 0-9 ...
    if (!($mutation =~ /[A-Za-z]/))
    {
        next;
    }


    # flag sample as having some sort of mutation assay findings
    $seen_sample_hash{$sample} = 1;

    # keep track of t_alt_count statistics
    if (defined($tdepth_col) && defined($talt_col))
    {
        $t_alt   = $array[$talt_col];

        # t_alt_counts > 0        
        if (defined($t_alt) && is_number($t_alt) && $t_alt > 0)
        {
            $count_talt_nonzero++;
        }
        # 0 or bogus t_alt_counts
        else
        {
            $count_talt_zero++;
        }
    }



    # skip stuff we aren't interested in
    if ($ok_flag == 0)
    {
        next;
    }


    # append varclass to end of cdna mutations, to clarify what they do
    if (!($mutation =~ /\bp\./) &&
        $varclass =~ /[A-Za-z]/)
    {
        $abbrev = $varclass;

        # abbreviate varclass
        $abbrev =~ s/^frameshift_deletion/fs_del/;
        $abbrev =~ s/^frameshift_insertion/fs_ins/;
        $abbrev =~ s/^frameshift_substitution/fs_sub/;
        $abbrev =~ s/^nonframeshift_deletion/nfs_del/;
        $abbrev =~ s/^nonframeshift_insertion/nfs_ins/;
        $abbrev =~ s/^nonframeshift_substitution/nfs_sub/;
        $abbrev =~ s/^nonsynonymous_SNV/ns/;
        # $abbrev =~ s/^splicing/sp/;
        $abbrev =~ s/^stopgain_SNV/stopgain/;
        $abbrev =~ s/^stoploss_SNV/stoploss/;
        $abbrev =~ s/^synonymous_SNV/syn/;

        if ($mutation eq $varclass)
        {
            $mutation = $abbrev;
        }
        else
        {
            $mutation .= '_' . $abbrev;
        }
        
        if ($exon =~ /[A-Za-z0-9]/ && $exon ne '0')
        {
            if ($exon =~ /exon/i)
            {
                $mutation .= '_' . $exon;
            }
            elsif ($exon =~ /[0-9]/)
            {
                $mutation .= '_exon' . $exon;
            }
            else
            {
                $mutation .= '_' . $exon;
            }
        }
    }
    
    if ($freq_flag && defined($tdepth_col) && defined($talt_col))
    {
        $t_depth = $array[$tdepth_col];
        $t_alt   = $array[$talt_col];
        
        $freq = 0;
        if ($t_depth)
        {
            $freq = $t_alt / $t_depth;
        }
        
        if ($freq > 0)
        {
            $mutation .= sprintf " (%d, %.1f%%)",
                $t_alt,
                100 * $freq;
        }
        else
        {
            $mutation .= sprintf " (NA, NA%%)";
        }
    }


    # debug code
    if (0)
    {
        if ($protein_flag)
        {
            if (!($mutation =~ /\bp\./))
            {
                printf STDERR "DEBUG --\t%s\t%s\t%s\n",
                    $mutation, $symbol, $sample;
            }
        }
        if ($cdna_flag)
        {
            if (!($mutation =~ /\bc\./))
            {
                printf STDERR "DEBUG --\t%s\t%s\t%s\n",
                    $mutation, $symbol, $sample;
            }
        }
    }

    
    # save simplified mutation
    $mutation_hash{$geneid}{$sample}{$type}{$mutation} = 1;
    
    $sample_type_hash{$sample}{$type} = 1;
    
    if ($output_table_flag)
    {
        for ($i = 0; $i < @array; $i++)
        {
            $value = $array[$i];
            
            if ($value =~ /\S/)
            {
                $full_table_array[$row_kept][$i] = $value;

                # for identifying columns with data,
                # treat 0's as NA's for counting purposes
                if (is_number($value) && $value == 0.0)
                {
                    next;
                }
                # also skip "none", "unk", "unknown"
                if (lc $value eq 'none' || lc $value eq 'unk' ||
                    lc $value eq 'unknown')
                {
                    next;
                }
                $seen_col_hash{$i} = 1;
            }
        }
    }
    
    $row_kept++;
}


@sample_array = sort {lc $a cmp lc $b} keys %seen_sample_hash;
@geneid_array = sort {lc $geneid_to_symbol_hash{$a} cmp lc $geneid_to_symbol_hash{$b}}
                     keys %seen_geneid_ok_hash;


# re-sort on order from provided keep list
if (defined($keep_filename))
{
    @sample_array = sort { $keep_sample_hash{$a} <=> $keep_sample_hash{$b} }
                    @sample_array;
}


# sanity/error checking, check for conflicting entries
foreach $geneid (@geneid_array)
{
    if (defined($geneid_sanity_hash{$geneid}{chr}))
    {
        @temp_array = keys %{$geneid_sanity_hash{$geneid}{chr}};
        
        if (@temp_array > 1)
        {
            $bad_geneid_hash{$geneid} = 'chr';
            next;
        }
    }
    if (defined($geneid_sanity_hash{$geneid}{strand}))
    {
        @temp_array = keys %{$geneid_sanity_hash{$geneid}{strand}};
        
        if (@temp_array > 1)
        {
            $bad_geneid_hash{$geneid} = 'strand';
            next;
        }
    }
    if (defined($geneid_sanity_hash{$geneid}{symbol}))
    {
        @temp_array = keys %{$geneid_sanity_hash{$geneid}{symbol}};
        
        if (@temp_array > 1)
        {
            $bad_geneid_hash{$geneid} = 'symbol';
            next;
        }
    }
}


# output full spreadsheet, filtered to remove mutations we don't want
if ($output_table_flag)
{
  # output filtered header line
  $j = 0;
  for ($i = 0; $i < @header_array; $i++)
  {
    if (defined($seen_col_hash{$i}))
    {
        $header = $header_array[$i];

        if ($j)
        {
            print "\t";
        }
        
        print "$header";
        
        $j++;
    }
  }
  print "\n";
  
  # output filtered data
  for ($row = 0; $row < $row_kept; $row++)
  {
    $j = 0;
    for ($i = 0; $i < @header_array; $i++)
    {
        if (defined($seen_col_hash{$i}))
        {
            $value = $full_table_array[$row][$i];

            if (!defined($value))
            {
                $value = '';
            }

            if ($j)
            {
                print "\t";
            }

            print "$value";
            
            $j++;
        }
    }
    print "\n";
  }
}
# output row/col gene/sample 2D grid
else
{
  # print header
  printf "%s %s\t%s\t%s", $geneid_type, 'GeneID', 'Symbol', 'Accession';
  foreach $sample (@sample_array)
  {
    printf "\t%s", $sample;
  }
  printf "\n";

  foreach $geneid (@geneid_array)
  {
    # skip conflicting geneids (colliding gene symbols)
    if (defined($bad_geneid_hash{$geneid}))
    {
        @temp_array = sort keys %{$geneid_sanity_hash{$geneid}{chr}};
        $chr = join ',', @temp_array;

        @temp_array = sort keys %{$geneid_sanity_hash{$geneid}{strand}};
        $strand = join ',', @temp_array;

        @temp_array = sort keys %{$geneid_sanity_hash{$geneid}{symbol}};
        $symbol = join ',', @temp_array;

        printf STDERR "WARNING -- skipping geneid %s due to conflicting %s:   %s   %s   %s\n",
            $geneid, $bad_geneid_hash{$geneid},
            $chr,
            $strand,
            $symbol;

        next;
    }
    
    $symbol = $geneid_to_symbol_hash{$geneid};
    
    $refseq = '';
    if (defined($geneid_to_refseq_hash{$geneid}))
    {
        @temp_array = sort keys %{$geneid_to_refseq_hash{$geneid}};
        
        $refseq = join ';', @temp_array;
    }

    printf "%s", $geneid;
    printf "\t%s", $symbol;
    printf "\t%s", $refseq;

    foreach $sample (@sample_array)
    {
        $mutation = '.';

        # take first type we come to alphabetically
        # for TCGA, D comes before W
        @type_array = sort keys %{$sample_type_hash{$sample}};
        $type = $type_array[0];
        
        if (defined($mutation_hash{$geneid}) &&
            defined($mutation_hash{$geneid}{$sample}) &&
            defined($mutation_hash{$geneid}{$sample}{$type}))
        {
            @mutation_array = sort cmp_mutations keys %{$mutation_hash{$geneid}{$sample}{$type}};

            $mutation = join ';', @mutation_array;
        }
        
        printf "\t%s", $mutation;
    }
    printf "\n";
  }
}

$talt_zero_freq = 1.0;
$count_total    = $count_talt_zero + $count_talt_nonzero;
if ($count_total)
{
    $talt_zero_freq = $count_talt_zero / $count_total;
}
printf STDERR "t_alt_count zeros:\t%d / %d = %f\n",
    $count_talt_zero, $count_total, $talt_zero_freq;

#if ($talt_zero_freq < 0.05)
#{
#    printf STDERR "WARNING -- recommend enabling --filter-alt-zero to remove poor-evidence calls\n";
#}
