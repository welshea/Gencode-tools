#!/usr/bin/perl -w


# 2024-11-05:  do not strip version numbers from ENSG
# 2024-01-19:  keep cds_start_NF that are in-frame
# 2024-01-18:  filter all cds_start_NF tags
# 2023-06-20:  keep additional curated sources, such as Ensembl_canon
# 2019-05-20:  added support for mouse accessions
# 2021-05-13:  disable chromosome chr# stripping and M/MT renaming

use Scalar::Util qw(looks_like_number);
use File::Basename;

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


%filtered_by_notgreat_hash = ();
%filtered_other_hash = ();
%kept_enst_hash = ();
%kept_ensg_hash = ();
%total_enst_hash = ();
%total_ensg_hash = ();

$opt_filter_minimal = 0;
$opt_filter_more    = 1;


# read in command line options
$error_flag = 0;
$gtf_filename = '';
for ($i = 0; $i < @ARGV; $i++)
{
    $field = $ARGV[$i];

    # options
    if ($field =~ /^--/)
    {
        # currently, only filters cds_start_NF tags
        if ($field =~ /^--minimal-filter$/ ||
            $field =~ /^--filter-minimal$/)
        {
            $opt_filter_minimal = 1;
            $opt_filter_more    = 0;
        }
        elsif ($field =~ /^--filter-more$/)
        {
            $opt_filter_more    = 1;
            $opt_filter_minimal = 0;
        }
        else
        {
            $error_flag = 1;
        }
    }
    # GTF file
    elsif ($gtf_filename eq '')
    {
        $gtf_filename = $field;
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

    printf STDERR "Usage: $program_name [options] unfiltered.gtf > filtered.gtf\n";
    printf STDERR "  Options:\n";
    printf STDERR "    --filter-minimal     only remove out-of-frame cds_start_NF transcripts\n";
    printf STDERR "    --filter-more        only keep the \"best\" transcripts (default)\n";
    printf STDERR "\n";
    printf STDERR "  Default (--filter-more) filtering removes:\n";
    printf STDERR "    out-of-frame cds_start_NF transcripts\n";
    printf STDERR "    non-transcribed pseudogenes\n";
    printf STDERR "    TEC (to be experimentally confirmed) genes/transcripts\n";
    printf STDERR "    transcripts not tagged with any of the following:\n";
    printf STDERR "      appris, basic, CCDS, Ensembl_canonical, MANE\n";
    printf STDERR "\n";
    printf STDERR "  Reasoning:\n";
    printf STDERR "    Out-of-frame cds_start_NF trigger ANNOVAR translation bugs.\n";
    printf STDERR "    Non-transcribed pseudogenes shouldn't be generating any transcripts.\n";
    printf STDERR "    TEC are generally hypothetical, and may not have much evidence.\n";
    printf STDERR "    Keep remaining transcripts tagged with any indicator of \"best-ness\".\n";
    printf STDERR "\n";
    printf STDERR "    The idea is that removing less-likely to be expressed transcript models\n";
    printf STDERR "    from consideration could, potentially, result in more accurate quantitation\n";
    printf STDERR "    of the remaining, most-likely to be expressed, transcripts.  It should\n";
    printf STDERR "    also help with FDR calculations, since N shouldn't be as inflated with\n";
    printf STDERR "    non-existent genes/transcripts.\n";

    exit(1);
}


open GTF_FILE, "$gtf_filename" or die "can't open file $gtf_filename\n";


$cds_start_buffer = '';
$cds_start_nf     =  0;   # NF = 1
$cds_frame        = -1;   # frame of 1st CDS exon; uninitialized = -1

$exclude_flag = 0;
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
#    $start  = $fields[3];	# integer-value (1-based)
#    $end    = $fields[4];	# integer-value (1-based ??)
#    $score  = $fields[5];	# score (not used)
#    $strand = $fields[6];	# genomic strange {+,-}
    $phase  = $fields[7];	# genomics phase (codon register} {0,1,2}
    $misc   = $fields[8];	# additional key-value pairs
    
    @sub_field_array = split /;/, $misc;

    $exclude_flag    = 0;
    $ensg            = '';
    $enst            = '';
    $tag             = '';
    $gene_type       = '';
    $transcript_type = '';
    
    # ugh, there can be multiple instance of the same key on each row
    %key_hash = ();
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
    }
    
    foreach $key (keys %key_hash)
    {
        @value_array = sort keys %{$key_hash{$key}};
        $string = join '|', @value_array;
        
        if ($string =~ /^ENS[A-Z]{0,3}G/)
        {
            $ensg = $string;
        }
        
        if ($string =~ /^ENS[A-Z]{0,3}T/)
        {
            $enst = $string;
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
    if ($exclude_flag == 0 &&
        $cds_start_nf && $type eq 'CDS' &&
        $cds_frame == -1 && is_number($phase) && $phase >= 0)
    {
        $cds_frame = $phase;
    
        # keep it
        if ($cds_frame == 0)
        {
            # print gene row if we haven't printed it yet
            if (!defined($printed_ensg_hash{$ensg}))
            {
                print "$line_gene\n";
            }
            $printed_ensg_hash{$ensg} = 1;

            # print the buffer we've stored up
            print $cds_start_buffer;
        }
    }
    
    # we're excluding everything under this cds_start_NF
    if ($cds_start_nf && $cds_frame > 0)
    {
        if ($enst =~ /[A-Za-z0-9]/)
        {
            $filtered_by_notgreat_hash{$enst} = 1;
        }

        $exclude_flag = 1;

        # clear the buffer, we aren't keeping it
        $cds_start_buffer = '';
    }

    # discard non-transcribed pseudogenes, TEC (sketchy) genes
    if ($opt_filter_minimal == 0)
    {
      if ($gene_type eq 'TEC' ||
          $transcript_type eq 'TEC' ||
          ($transcript_type =~ /pseudo/ &&
           !($transcript_type =~ /transcribed/) &&
           !($transcript_type =~ /translated/) &&
           !($transcript_type =~ /polymorphic/)))
      {
        if ($exclude_flag == 0 &&
            $enst =~ /[A-Za-z0-9]/)
        {
            $filtered_other_hash{$enst} = 1;
        }

        $exclude_flag = 1;
      }
    }

    # discard non-basic transcripts
    if ($opt_filter_minimal == 0)
    {
      if ($ensg =~ /[A-Za-z0-9]/ &&
          $enst =~ /[A-Za-z0-9]/)
      {
        if ($tag =~ /[A-Za-z0-9]/)
        {
           # basic gets us most transcripts; 104418 (v30)
           # appris gains another 416
           # mane_select doesn't actually gain us any over basic + appris
           #  (16 not in basic, all of which are in appris)
           #
           # VIM is an important gene covered by appris/mane but not by basic
           if (!($tag =~ /MANE_/i) &&
               !($tag =~ /appris/) &&
               !($tag =~ /CCDS/) &&
               !($tag =~ /Ensembl_canon/i) &&
               !($tag =~ /basic/))
           {
               if ($exclude_flag == 0)
               {
                   $filtered_by_notgreat_hash{$enst} = 1;
               }

               $exclude_flag = 1;
           }
       }
       else
       {
           if ($exclude_flag == 0)
           {
               $filtered_by_notgreat_hash{$enst} = 1;
           }

           $exclude_flag = 1;
       }
     }
    }

    
    # save gene line for later
    if ($type eq 'gene')
    {
        $line_gene = $line;
    }
    
    if ($ensg =~ /[A-Za-z0-9]/ &&
        $enst =~ /[A-Za-z0-9]/)
    {
        $total_enst_hash{$enst} = 1;
        $total_ensg_hash{$ensg} = 1;

        # we're sure we're keeping it, done with any cds_start_NF stuff
        if ($exclude_flag == 0 &&
            !($cds_start_nf && $cds_frame == -1))
        {
            $kept_enst_hash{$enst} = 1;
            $kept_ensg_hash{$ensg} = 1;
        }
    }
    
    # print gene row if we haven't printed it yet
    if ($type ne 'gene' && $exclude_flag == 0 && $ensg =~ /[A-Za-z0-9]/)
    {
        if (!defined($printed_ensg_hash{$ensg}))
        {
            # we're sure we're keeping it, done with any cds_start_NF stuff
            if (!($cds_start_nf && $cds_frame == -1))
            {
                print "$line_gene\n";

                $printed_ensg_hash{$ensg} = 1;
            }
        }
    }
    
    # print non-gene rows
    if ($exclude_flag == 0 && $type ne 'gene')
    {
        # buffer it for later
        if ($cds_start_nf && $cds_frame == -1)
        {
            $cds_start_buffer .= "$line\n";
        }
        # print it normally
        else
        {
            print "$line\n";
        }
    }
}

# print out stats
@temp_array      = keys %filtered_by_notgreat_hash;
$count_by_notgreat = @temp_array;
@temp_array      = keys %filtered_other_hash;
$count_by_other  = @temp_array;
@temp_array      = keys %kept_enst_hash;
$count_kept_t    = @temp_array;
@temp_array      = keys %kept_ensg_hash;
$count_kept_g    = @temp_array;
@temp_array      = keys %total_enst_hash;
$count_total_t   = @temp_array;
@temp_array      = keys %total_ensg_hash;
$count_total_g   = @temp_array;

printf STDERR "FILTER_STATS\t%s\t%d\n",
    'Total_G', $count_total_g;
printf STDERR "FILTER_STATS\t%s\t%d\n",
    'Total_T', $count_total_t;
printf STDERR "FILTER_STATS\t%s\t%d\t%f\n",
    'Kept_G',  $count_kept_g, 100 * $count_kept_g / $count_total_g;
printf STDERR "FILTER_STATS\t%s\t%d\t%f\n",
    'Kept_T',  $count_kept_t, 100 * $count_kept_t / $count_total_t;
printf STDERR "FILTER_STATS\t%s\t%d\t%f\n",
    'ExcludedNotGreat', $count_by_notgreat, 100 * $count_by_notgreat / $count_total_t;
printf STDERR "FILTER_STATS\t%s\t%d\t%f\n",
    'ExcludedPseudoTEC', $count_by_other, 100 * $count_by_other / $count_total_t;
