#!/usr/bin/perl -w


# 2026-02-02:  bugfix _PAR_Y behavior on newer gencode versions
# 2026-02-02:  bugfix .# ENSG/ENST version behavior on newer gencode vesions
# 2026-01-30:  bugfix, forgot to initialize future-version replaced ENST
# 2024-10-24:  add --print-all option, clean up code
# 2024-10-24:  slight edits to usage statement
# 2024-10-22:  bugfix, store future enst under old ensg instead of new


use Scalar::Util qw(looks_like_number);
use File::Basename;


# Trained on Gencode v39 h38 (2021-05or12), UniProt 2021_04,
# PeptideAtlas 2020-01
#
# Individual appris conditional probability of PeptideAtlas observation:
#   appris_pri_4	36.76390650
#   appris_pri_3	34.07122440
#   appris_pri_1	30.91378886
#   appris_pri_2	27.54848720
#   appris_pri_5	22.99095263
#   appris_alt_1	21.56349898
#   appris_alt_2	 9.61900282
#
#   appris_pri_3 is based on strong proteomics support, while appris_pri_2 is
#   based on strong machine learning support, so it is perhaps unsurprising
#   that they have better/worse agreement with PeptideAtlas.
#
# Geometric mean of number of sources (concordance with other sources):
#   appris_pri_1	5.898462021
#   appris_pri_3	5.882389038
#   appris_pri_4	5.868882610
#   appris_pri_2	5.848131134
#   appris_pri_5	4.938857324
#   appris_alt_1	3.677778866
#   appris_alt_2	3.359279529
#
#   appris_pri_5 (longest isoform) is noticably worse than the other primaries,
#   in both conditional probability and concordance with other sources.
#   Since it isn't clear which of the appris_pri_1-4 best capture "the truth",
#   we will lump appris primary 1-4 together, then use decimals to sub-rank
#   them by appris support level.  appris_pri_5, appris_alt_1, and appris_alt_2
#   will be kept separate, due to both theoretical and emperical reasons.
#
# Emperical log odds scores from PeptideAtlas conditional probabilities:
#
# (#tag PeptideAtlas / #tag all) / (#not-tag PeptideAtlas / #not-tag all)
# units are log2(A * above enrichment), where A (~5.779874) is set so that
# the lowest scoring tag is 1.0.  Values are then scaled so the highest
# possible score is 10000.  Scaling to sum to 10000 is so that we have
# enough significant digits that all observed sums are unique.
#
$tag_rank_hash{basic}        =  2068;
$tag_rank_hash{swissprot}    =  1729;    # Gencode doesn't have this
$tag_rank_hash{ens_canon}    =  1627;    # only in Gencode >= v38
$tag_rank_hash{ccds}         =  1597;
$tag_rank_hash{appris_pri_1} =  1507.4;
$tag_rank_hash{appris_pri_2} =  1507.3;
$tag_rank_hash{appris_pri_3} =  1507.2;
$tag_rank_hash{appris_pri_4} =  1507.1;  # longest CDS
$tag_rank_hash{mane_sel}     =  1472;
$tag_rank_hash{appris_pri_5} =   679;    # longest transcript
$tag_rank_hash{appris_alt_1} =   651;
$tag_rank_hash{mane_clin}    =   372;
$tag_rank_hash{appris_alt_2} =   300;    # lowest observed combined score
# no tag at all would be     =  -800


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


# sort numeric parts as numbers, not strings
sub cmp_args_alphanumeric
{
    my @array_a = split /([0-9]+)/, $_[0];
    my @array_b = split /([0-9]+)/, $_[1];
    my $count_a = @array_a;
    my $count_b = @array_b;
    my $min_count;
    my $i;
    my $j;
    
    $min_count = $count_a;
    if ($count_b < $min_count)
    {
        $min_count = $count_b;
    }
    
    for ($i = 0; $i < $min_count; $i += 2)
    {
        # even fields sort alphabetically
        if ($array_a[$i] lt $array_b[$i]) { return -1; }
        if ($array_a[$i] gt $array_b[$i]) { return  1; }
        
        # odd fields sort numerically
        $j = $i + 1;
        if ($j < $min_count)
        {
            if ($array_a[$j] < $array_b[$j]) { return -1; }
            if ($array_a[$j] > $array_b[$j]) { return  1; }
        }
    }

    # sort shorter remaining portion first
    if ($count_a < $count_b) { return -1; }
    if ($count_a > $count_b) { return  1; }

    # this shouldn't ever trigger
    return $_[0] cmp $_[1];
}


# Problems with ENSG00000050426:
#
#    Gencode v30:
#       ENST00000262055.9  basic|CCDS|MANE_Select        (sum 5137)
#       ENST00000552739.5  appris_principal_1|basic|CCDS (sum 5172.4))
#    Gencode v38:
#       ENST00000262055.9  appris_principal_1|basic|CCDS|Ensembl_canonical|MANE_Select
#       ENST00000552739.5  basic|CCDS
#
#    Ensembl_canonical wasn't added to Gencode until v38.
#    In v30, old APPRIS got it wrong, and we don't have Ensembl_canonical to
#      rescue it, so since APPRIS weights higher than MANE, v30 picks
#      what we know in the future to be the wrong transcript.
#
#    Solution: read in both v30 and v38 GTF files to replace v30 information
#
# What to do about transcripts retired in the future?
# Often, they appear to be near-duplicates of still-existing transcripts, so
# we want to down-weight them relative to ones that still exist, so that
# they sort last within each sorting rule.
#
sub cmp_enst
{
    my $enst_a = $a;
    my $enst_b = $b;
    my $value_a;
    my $value_b;
    

    # sort transcripts that trigger ANNOVAR bug last
    if (!defined($enst_annotation_hash{$enst_a}{'annovar_bug'}) &&
         defined($enst_annotation_hash{$enst_b}{'annovar_bug'}))
    {
        return -1;
    }
    if ( defined($enst_annotation_hash{$enst_a}{'annovar_bug'}) &&
        !defined($enst_annotation_hash{$enst_b}{'annovar_bug'}))
    {
        return  1;
    }
    

    # then transcripts with higher canonicality score first
    $value_a = $enst_annotation_hash{$enst_a}{'score_canonical'};
    $value_b = $enst_annotation_hash{$enst_b}{'score_canonical'};
    if (defined($gtf_filename2))
    {
        if (!defined($seen_second_file_hash{$enst_a})) { $value_a /= 1000; }
        if (!defined($seen_second_file_hash{$enst_b})) { $value_b /= 1000; }
    }
    if ($value_a > $value_b) { return -1; }
    if ($value_a < $value_b) { return  1; }


    # then sketchy transcripts (TEC, non-transcribed pseudogenes) last
    if (!defined($enst_annotation_hash{$enst_a}{'TECntpg'}) &&
         defined($enst_annotation_hash{$enst_b}{'TECntpg'}))
    {
        return -1;
    }
    if ( defined($enst_annotation_hash{$enst_a}{'TECntpg'}) &&
        !defined($enst_annotation_hash{$enst_b}{'TECntpg'}))
    {
        return  1;
    }
    

    # then longer proteins first
    $value_a = $enst_annotation_hash{$enst_a}{'sum_cds'};
    $value_b = $enst_annotation_hash{$enst_b}{'sum_cds'};
    if (defined($gtf_filename2))
    {
        if (!defined($seen_second_file_hash{$enst_a})) { $value_a /= 1000; }
        if (!defined($seen_second_file_hash{$enst_b})) { $value_b /= 1000; }
    }
    if ($value_a > $value_b) { return -1; }
    if ($value_a < $value_b) { return  1; }


    # then longer transcripts first
    $value_a = $enst_annotation_hash{$enst_a}{'sum_exons'};
    $value_b = $enst_annotation_hash{$enst_b}{'sum_exons'};
    if (defined($gtf_filename2))
    {
        if (!defined($seen_second_file_hash{$enst_a})) { $value_a /= 1000; }
        if (!defined($seen_second_file_hash{$enst_b})) { $value_b /= 1000; }
    }
    if ($value_a > $value_b) { return -1; }
    if ($value_a < $value_b) { return  1; }

    # then remaining retired transcripts last 
    $value_a = 1;
    $value_b = 1;
    if (defined($gtf_filename2))
    {
        if (!defined($seen_second_file_hash{$enst_a})) { $value_a = 0; }
        if (!defined($seen_second_file_hash{$enst_b})) { $value_b = 0; }

        if ($value_a > $value_b) { return -1; }
        if ($value_a < $value_b) { return  1; }
    }

    # break remaining ties alphanumerically by transcript identifier
    return cmp_args_alphanumeric($enst_a, $enst_b);
}


sub read_in_gtf_file
{
    $filename             = $_[0];
    $first_or_second_flag = $_[1];

    open GTF_FILE, "$filename" or die "can't open file $filename\n";
    
    $cds_start_buffer = '';
    $cds_start_nf     =  0;   # NF = 1
    $cds_frame        = -1;   # frame of 1st CDS exon; uninitialized = -1
    
    while(defined($line=<GTF_FILE>))
    {
        # skip comments
        if ($line =~ /^#/)
        {
            next;
        }
    
        $line =~ s/[\r\n]+//g;
    
        # strip weird _# crap from ends of lifted-h37 accessions
        $line =~ s/(\"*ENS[A-Z]+[0-9.]+)_\d+/$1/g;
        $line =~ s/(\"*OTTHUM[A-Z]+[0-9.]+)_\d+/$1/g;
    
        # strip versions
        # the same ENST can have multiple versions, each to a different ENSG !!
        # OTTHUM has similar problems on these same cases
        #
        # so far, no ENSG version conflicts, so we'll keep stripping those for now
        #
    #    $line =~ s/(\"*ENS(?:MUS)*[A-Z]+[0-9]+)\.\d+/$1/g;
    #    $line =~ s/(\"*ENS[A-Z]{0,3}GR*[0-9]+)\.\d+/$1/g;
    #    $line =~ s/(\"*OTT(?:HUM|MUS)[A-Z]+[0-9]+)\.\d+/$1/g;
    
        @fields = split /\t/, $line;
    
        # clean up fields, paranoia
        for ($i = 0; $i < @fields; $i++)
        {
            $fields[$i] =~ s/^\s+//;
            $fields[$i] =~ s/\s+$//;
        }
        
        ## fix chromosome
        # $chr = $fields[0];
        # $chr =~ s/^chrM\b/MT/;
        # $chr =~ s/^chr//;
        # $fields[0] = $chr;
        
        # remake cleaned line
        $line = join "\t", @fields;
        
        if (@fields < 9)
        {
            print "$line\n";
            next;
        }
    
        
    #    $chr    = $fields[0];	# chromosome name {chr1, chr2, etc.}
    #    $source = $fields[1];	# annotation source {ENSEMBL,HAVANA}
        $type   = $fields[2];	# feature type {gene, transcript, exon, etc.}
        $start  = $fields[3];	# integer-value (1-based)
        $end    = $fields[4];	# integer-value (1-based ??)
    #    $score  = $fields[5];	# score (not used)
    #    $strand = $fields[6];	# genomic strange {+,-}
        $phase  = $fields[7];	# genomics phase (codon register} {0,1,2}
        $misc   = $fields[8];	# additional key-value pairs
        
        @sub_field_array = split /;/, $misc;
    
        $ensg            = '';
        $ensg_strip      = '';
        $ensg_new        = '';
        $enst            = '';
        $enst_strip      = '';
        $enst_new        = '';
        $tag             = '';
        $gene_type       = '';
        $transcript_type = '';
        
        # ugh, there can be multiple instance of the same key on each row
        %key_hash       = ();
        %key_order_hash = ();
        $order          = 0;
        foreach $sub_field (@sub_field_array)
        {
            $sub_field =~ s/^\s+//;
            $sub_field =~ s/\s+$//;
    
            $sub_field =~ m/^(\w+)\s+(.*)/;
            
            $key   = $1;
            $value = $2;
    
            # strip beginning/end quotes
            $value =~ s/^\"//;
            $value =~ s/\"$//;
            
            # strip versions
    #        if ($key eq 'gene_id' ||
    #            $key eq 'transcript_id')
    #        if ($key eq 'gene_id')
    #        {
    #            $value =~ s/\.\d+//;
    #        }
            
            $key_hash{$key}{$value} = 1;
            
            $key_order_hash{$key} = $order++;
        }
        
        # order the keys in the order they were encountered,
        # otherwise we can get incorrect/indeterministic behavior
        @key_array = sort { $key_order_hash{$a} <=> $key_order_hash{$b} }
                     keys %key_hash;
        
        # ENSG and ENST can occur multiple times on a line,
        # some with versions and some without versions
        # replace unversioned with versioned
        foreach $key (@key_array)
        {
            @value_array = sort keys %{$key_hash{$key}};
            $string = join '|', @value_array;
            
            if ($string =~ /^ENS[A-Z]{0,3}G/)
            {
                $ensg_new   = $string;
                $ensg_strip = $ensg_new;
                $ensg_strip =~ s/\.\d+(_PAR_[A-Z]$|$)/$1/;
            }
            
            if ($string =~ /^ENS[A-Z]{0,3}T/)
            {
                $enst_new   = $string;
                $enst_strip = $enst_new;
                $enst_strip =~ s/\.\d+(_PAR_[A-Z]$|$)/$1/;
             }
            
            if ($ensg_new =~ /[A-Za-z0-9]/)
            {
                # replace empty with current, whether versioned or not
                if ($ensg eq '')
                {
                    $ensg = $ensg_new;
                }
                # replace unversioned with current
                elsif ($ensg_new ne $ensg_strip &&
                       $ensg     eq $ensg_strip)
                {
                    $ensg = $ensg_new;
                }
                ## replace with longer, for _PAR_Y
                #elsif (length $ensg_new > length $ensg)
                #{
                #    $ensg = $ensg_new;
                #}
            }
            if ($enst_new =~ /[A-Za-z0-9]/)
            {
                # replace empty with current, whether versioned or not
                if ($enst eq '')
                {
                    $enst = $enst_new;
                }
                # replace unversioned with current
                elsif ($enst_new ne $enst_strip &&
                       $enst     eq $enst_strip)
                {
                    $enst = $enst_new;
                }
                ## replace with longer, for _PAR_Y
                #elsif (length $enst_new > length $enst)
                #{
                #    $enst = $enst_new;
                #}
            }
            
            if ($key eq 'tag')
            {
                $tag = $string;
            }
    
            if ($key eq 'gene_type')
            {
                $gene_type = $string;
            }
            
            if ($key eq 'transcript_type')
            {
                $transcript_type = $string;
            }
        }

        # do we replace old Gencode version with new version?
        if (defined($first_or_second_flag) &&
            $first_or_second_flag >= 2 &&
            $enst ne '')
        {
            if (defined($enst_strip_hash{$enst_strip}))
            {
                @temp_enst_array =
                    sort keys %{$enst_strip_hash{$enst_strip}};
                
                # use old ENST version
                if (@temp_enst_array == 1)
                {
                    $enst = $temp_enst_array[0];
                }
                # multiple versions in original GTF file
                else
                {
                    # must have exact version match to use it
                    if (!defined($enst_strip_hash{$enst_strip}{$enst}))
                    {
                        printf STDERR "Skipping ambiguous newer %s  %s\n",
                            $ensg, $enst;

                        next;
                    }
                }
            }
            # not in original GTF file, skip it
            else
            {
                next;
            }
            
            # wipe old data so that we can replace it with newer data
            if (!defined($seen_second_file_hash{$enst}))
            {
                delete $enst_annotation_hash{$enst};
                $seen_second_file_hash{$enst} = 1;

                # initialize to zero, in case there are no canonicality tags
                $enst_annotation_hash{$enst}{'score_canonical'} = 0;
                
                # zero out missing exon and cds sums
                if (!defined($enst_annotation_hash{$enst}{'sum_exons'}))
                {
                    $enst_annotation_hash{$enst}{'sum_exons'} = 0;
                }
                if (!defined($enst_annotation_hash{$enst}{'sum_cds'}))
                {
                    $enst_annotation_hash{$enst}{'sum_cds'} = 0;
                }
                
                #print STDERR "Replacing $enst\n";
            }
        }
        
        # populate some book keeping from original gtf file
        if ($first_or_second_flag <= 1 &&
            $enst =~ /[A-Za-z0-9]/ && $ensg =~ /[A-Za-z0-9]/)
        {
            $enst_annotation_hash{$enst}{'ensg'} = $ensg;
            $ensg_to_enst_hash{$ensg}{$enst}     = 1;
            $enst_strip_hash{$enst_strip}{$enst} = 1;
        }
        
        # initialize cds_start_NF book keeping
        if ($type eq 'transcript')
        {
            $cds_start_buffer = '';
            $cds_start_nf     =  0;
            $cds_frame        = -1;
        }
    
    
        # cds_start_NF are *NOT* guaranteed to be frame-aligned
        # they are, in fact, often not in-frame
        # discard these, since their translated proteins are often junk
        #
        # I thought that basic already discarded these, but it looks like
        # this is not the case.
        #
        # set up more book keeping
        if ($ensg =~ /[A-Za-z0-9]/ &&
            $enst =~ /[A-Za-z0-9]/ &&
            $tag  =~ /cds_start_nf/i)
        {
            # we might filter it, won't know until we read in the first CDS
            $cds_start_nf = 1;
        }
    
        # do we keep the cds_start_NF or not?
        # check the frame of the first CDS exon
        if ($cds_start_nf && $type eq 'CDS' &&
            $cds_frame == -1 && is_number($phase) && $phase >= 0)
        {
            $cds_frame = $phase;
        }
        
        # missing start codon, not in-frame
        # ANNOVAR doesn't handle this correctly
        if ($cds_start_nf && $cds_frame > 0)
        {
            if ($enst =~ /[A-Za-z0-9]/ && $ensg =~ /[A-Za-z0-9]/)
            {
                $enst_annotation_hash{$enst}{'annovar_bug'} = 1;
            }
        }
    
        # non-transcribed pseudogenes, TEC (sketchy) genes
        if ($gene_type eq 'TEC' ||
            $transcript_type eq 'TEC' ||
            ($transcript_type =~ /pseudo/ &&
             !($transcript_type =~ /transcribed/) &&
             !($transcript_type =~ /translated/) &&
             !($transcript_type =~ /polymorphic/)))
        {
            if ($enst =~ /[A-Za-z0-9]/ && $ensg =~ /[A-Za-z0-9]/)
            {
                $enst_annotation_hash{$enst}{'TECntpg'} = 1;
            }
        }
        
        
        # sum exon lengths
        if ($type eq 'exon')
        {
            if (!defined($enst_annotation_hash{$enst}{'sum_exons'}))
            {
                $enst_annotation_hash{$enst}{'sum_exons'} = 0;
            }
            
            $enst_annotation_hash{$enst}{'sum_exons'} += abs($end - $start) + 1;
        }
    
        # sum CDS lengths
        if ($type eq 'CDS')
        {
            if (!defined($enst_annotation_hash{$enst}{'sum_cds'}))
            {
                $enst_annotation_hash{$enst}{'sum_cds'} = 0;
            }
            
            $enst_annotation_hash{$enst}{'sum_cds'} += abs($end - $start) + 1;
        }
    
    
        # only keep track of tags that tell us about potential abundance
        if ($tag =~ /[A-Za-z0-9]/)
        {
            if ($tag =~ /\bbasic\b/i)
            {
                $enst_annotation_hash{$enst}{'tag'}{basic} = 1;
            }
            if ($tag =~ /\b(appris_principal_[0-9]+)/i)
            {
                $temp = $1;
                $temp =~ s/principal/pri/;
                $enst_annotation_hash{$enst}{'tag'}{$temp} = 1;
            }
            if ($tag =~ /\b(appris_alternative_[0-9]+)/i)
            {
                $temp = $1;
                $temp =~ s/alternative/alt/;
                $enst_annotation_hash{$enst}{'tag'}{$temp} = 1;
            }
            if ($tag =~ /\bCCDS\b/i)
            {
                $enst_annotation_hash{$enst}{'tag'}{ccds} = 1;
            }
            if ($tag =~ /\bMANE_Select\b/i)
            {
                $enst_annotation_hash{$enst}{'tag'}{mane_sel} = 1;
            }
            if ($tag =~ /\bMANE_Plus_Clinical\b/i)
            {
                $enst_annotation_hash{$enst}{'tag'}{mane_clin} = 1;
            }
            if ($tag =~ /\bEnsembl_canonical\b/i)
            {
                $enst_annotation_hash{$enst}{'tag'}{ens_canon} = 1;
            }
        }
    }
    close GTF_FILE;
}


# begin main()

$opt_print_all_flag = 0;
$gtf_filename       = '';
$error_flag         = 0;

# read in command line options
for ($i = 0; $i < @ARGV; $i++)
{
    $field = $ARGV[$i];

    # options
    if ($field =~ /^--/)
    {
        if ($field =~ /^--print-all/i)
        {
            $opt_print_all_flag = 1;
        }
        else
        {
            $error_flag = 1;
        }
    }
    # GTF file for exact version we are using
    elsif ($gtf_filename eq '')
    {
        $gtf_filename = $field;
    }
    # GTF file from newer version of Gencode, updated canonicality flags
    # use v38 here when original version is < v38,
    # since Ensembl_canonical was added in v38
    elsif ($gtf_filename ne '')
    {
        $gtf_filename2 = $field;
    }
}

# read from stdin if no filename provided
if ($gtf_filename eq '')
{
    $gtf_filename = '-';
}

if ($error_flag || !defined($gtf_filename))
{
    $program_name = basename($0);

    printf STDERR "Usage: $program_name analyzed_version.gtf [future_version.gtf]\n";
    printf STDERR "  Options:\n";
    printf STDERR "    --print-all     print all transcripts, not just the most-canonical\n";
    printf STDERR "\n";
    printf STDERR "  If future_version.gtf is provided, information from the future, newer,\n";
    printf STDERR "  version of Gencode is used to replace information present in the older\n";
    printf STDERR "  version used for the original analysis.\n";
    printf STDERR "\n";
    printf STDERR "  If the original version of Gencode used for analysis is <= v37,\n";
    printf STDERR "  it is recommended to use Gencode v38 as the future version, since\n";
    printf STDERR "  the important Ensembl_canonical tag was added in v38, as well as\n";
    printf STDERR "  improved APPRIS and MANE annotations.\n";

    exit(1);
}


printf STDERR "Reading in $gtf_filename\n";
read_in_gtf_file($gtf_filename, 1);

if (defined($gtf_filename2))
{
    printf STDERR "Reading in $gtf_filename2\n";
    read_in_gtf_file($gtf_filename2, 2);
}


@enst_array = sort keys %enst_annotation_hash;
@ensg_array = sort keys %ensg_to_enst_hash;


# copy unversioned mappings to versioned mappings
foreach $ensg (@ensg_array)
{
    $ensg_strip =  $ensg;
    $ensg_strip =~ s/\.\d+(_PAR_[A-Z]$|$)/$1/;
    
    # versioned copy has an unversioned copy
    if ($ensg ne $ensg_strip &&
        defined($ensg_to_enst_hash{$ensg_strip}))
    {
        # copy the unversioned mappings to the versioned copy
        @temp_enst_array = keys %{$ensg_to_enst_hash{$ensg_strip}};
        foreach $enst (@temp_enst_array)
        {
            if (defined($enst_annotation_hash{$enst}))
            {
                #printf STDERR "UNVERSIONED\t%s\t%s\t%s\n",
                #    $ensg_strip, $ensg, $enst;

                $ensg_to_enst_hash{$ensg}{$enst} = 1;
            }
        }
    }
}

# remove unversioned ENSG that have versioned copies
foreach $ensg (@ensg_array)
{
    $ensg_strip =  $ensg;
    $ensg_strip =~ s/\.\d+(_PAR_[A-Z]$|$)/$1/;
    
    # versioned copy has an unversioned copy
    if ($ensg ne $ensg_strip &&
        defined($ensg_to_enst_hash{$ensg_strip}))
    {
        delete $ensg_to_enst_hash{$ensg_strip};
    }
}
@ensg_array = sort keys %ensg_to_enst_hash;


# remove any ENSG -> ENST mappings that didn't wind up existing
foreach $ensg (@ensg_array)
{
    @temp_enst_array = keys %{$ensg_to_enst_hash{$ensg}};
    foreach $enst (@temp_enst_array)
    {
        if (!defined($enst_annotation_hash{$enst}))
        {
            delete $ensg_to_enst_hash{$ensg}{$enst};
        }
    }
}

# delete any ENSG that doesn't map to any ENST
foreach $ensg (@ensg_array)
{
    @temp_enst_array = keys %{$ensg_to_enst_hash{$ensg}};
    
    if (@temp_enst_array == 0)
    {
        delete $ensg_to_enst_hash{$ensg};
    }
}
@ensg_array = sort keys %ensg_to_enst_hash;


# be paranoid, scan for multiple versioned ENSG of the same gene
%ensg_test_hash = ();
foreach $ensg (@ensg_array)
{
    $ensg_strip =  $ensg;
    $ensg_strip =~ s/\.\d+//;

    $ensg_test_hash{$ensg_strip}{$ensg} = 1;    
}
foreach $ensg_strip (sort keys %ensg_test_hash)
{
    @temp_ensg_array = sort keys %{$ensg_test_hash{$ensg_strip}};
    
    if (@temp_ensg_array > 1)
    {
        $ensg_string = join '|', @temp_ensg_array;
    
        printf STDERR "WARNING -- duplicate ENSG:\t%s\t%s\n",
            $ensg, $ensg_string;
    }
}


# score transcripts, zero out exon and cds sums when missing
foreach $enst (@enst_array)
{
    # initialize to zero, in case there are no canonicality tags
    $enst_annotation_hash{$enst}{'score_canonical'} = 0;
    
    # zero out missing exon and cds sums
    if (!defined($enst_annotation_hash{$enst}{'sum_exons'}))
    {
        $enst_annotation_hash{$enst}{'sum_exons'} = 0;
    }
    if (!defined($enst_annotation_hash{$enst}{'sum_cds'}))
    {
        $enst_annotation_hash{$enst}{'sum_cds'} = 0;
    }

    if (defined($enst_annotation_hash{$enst}{'tag'}))
    {
        @array     = keys %{$enst_annotation_hash{$enst}{'tag'}};
        $sum_score = 0;

        foreach $tag (@array)
        {
            $score = $tag_rank_hash{$tag};
            
            if (defined($score))
            {
                $sum_score += $score;
            }
        }
        
        $enst_annotation_hash{$enst}{'score_canonical'} = $sum_score;
    }
}


# print header line
printf "#%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
        'ensembl_gene_id',
        'ensembl_transcript_id',
        'canonicality_score',
        'cds_sum',
        'exon_sum',
        'tec_or_pseudo',
        'annovar_bug',
        'updated_from_future',
        'gencode_tags_updated';


# pick best transcript per gene
foreach $ensg (@ensg_array)
{
    @temp_enst_array = sort cmp_enst keys %{$ensg_to_enst_hash{$ensg}};
    
    for ($i = 0; $i < @temp_enst_array; $i++)
    {
        $enst = $temp_enst_array[$i];
    
        $ok_sketchy = 'ok';
        $ok_annovar = 'ok';

        if (defined($enst_annotation_hash{$enst}{'annovar_bug'}))
        {
            $ok_annovar = 'cds_bug';
        }
        if (defined($enst_annotation_hash{$enst}{'TECntpg'}))
        {
            $ok_sketchy = 'TECntpg';
        }

        $updated = 'onefile';
        if (defined($gtf_filename2))
        {
            $updated = 'oldenst';

            if (defined($seen_second_file_hash{$enst}))
            {
                $updated = 'updated';
            }
        }

        $tag_str = '';
        if (defined($enst_annotation_hash{$enst}{'tag'}))
        {
            @temp_array = sort {$tag_rank_hash{$b} <=> $tag_rank_hash{$a}}
                          keys %{$enst_annotation_hash{$enst}{'tag'}};
            $tag_str = join '|', @temp_array;
        }
    
        if ($i == 0 || $opt_print_all_flag)
        {
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
                $ensg, $enst,
            $enst_annotation_hash{$enst}{'score_canonical'},
            $enst_annotation_hash{$enst}{'sum_cds'},
            $enst_annotation_hash{$enst}{'sum_exons'},
            $ok_sketchy, $ok_annovar, $updated, $tag_str;
        }
    }
}
