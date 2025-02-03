#!/usr/bin/perl -w

# 2019-05-01 v1.0  initial release
# 2019-05-01 v1.1  case insensitive (previously case sensitive) sort subfields;
#                  mainly affects how "tag" subfields are sorted
# 2019-06-13       changes I didn't document here, don't remember
# 2021-05-07 v1.2  make sure chr# gets renamed to just #
# 2021-05-13 v1.3  revert the chr# stripping, hack in fixes in other scripts
# 2024-11-05 v1.4  print usage statement if -flag or --flags are given
# 2025-02-03 v1.5  allow - as file name

sub cmp_keys
{
    my $count_a;
    my $count_b;
    
    $count_a = $key_counts_hash{$a};
    $count_b = $key_counts_hash{$b};
    
    if ($count_a > $count_b) { return -1; }
    if ($count_a < $count_b) { return  1; }
    
    return $a cmp $b;
}

$chr_rename_hash{NC_000001} = 'chr1';
$chr_rename_hash{NC_000002} = 'chr2';
$chr_rename_hash{NC_000003} = 'chr3';
$chr_rename_hash{NC_000004} = 'chr4';
$chr_rename_hash{NC_000005} = 'chr5';
$chr_rename_hash{NC_000006} = 'chr6';
$chr_rename_hash{NC_000007} = 'chr7';
$chr_rename_hash{NC_000008} = 'chr8';
$chr_rename_hash{NC_000009} = 'chr9';
$chr_rename_hash{NC_000010} = 'chr10';
$chr_rename_hash{NC_000011} = 'chr11';
$chr_rename_hash{NC_000012} = 'chr12';
$chr_rename_hash{NC_000013} = 'chr13';
$chr_rename_hash{NC_000014} = 'chr14';
$chr_rename_hash{NC_000015} = 'chr15';
$chr_rename_hash{NC_000016} = 'chr16';
$chr_rename_hash{NC_000017} = 'chr17';
$chr_rename_hash{NC_000018} = 'chr18';
$chr_rename_hash{NC_000019} = 'chr19';
$chr_rename_hash{NC_000020} = 'chr20';
$chr_rename_hash{NC_000021} = 'chr21';
$chr_rename_hash{NC_000022} = 'chr22';
$chr_rename_hash{NC_000023} = 'chrX';
$chr_rename_hash{NC_000024} = 'chrY';
$chr_rename_hash{NC_012920} = 'chrM';


$filename = shift;

if (!defined($filename) || $filename =~ /^\-\-/)
{
    printf STDERR "Usage: program.pl gtf_file.gtf > tab_delimited_spreadsheet.txt\n";
    exit(1);
}


open INFILE, "$filename" or die "can't open file $filename\n";

$row = 0;
while(defined($line=<INFILE>))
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
    
    @fields = split /\t/, $line;

    # clean up fields, paranoia
    for ($i = 0; $i < @fields; $i++)
    {
        $fields[$i] =~ s/^\s+//;
        $fields[$i] =~ s/\s+$//;
    }
    
    $chr    = $fields[0];	# chromosome name {chr1, chr2, etc.}
#    $source = $fields[1];	# annotation source {ENSEMBL,HAVANA}
#    $type   = $fields[2];	# feature type {gene, transcrit, exon, etc.}
#    $start  = $fields[3];	# integer-value (1-based)
#    $end    = $fields[4];	# integer-value (1-based ??)
#    $score  = $fields[5];	# score (not used)
#    $strand = $fields[6];	# genomic strange {+,-}
#    $phase  = $fields[7];	# genomics phase (codon register} {0,1,2}
    $misc   = $fields[8];	# additional key-value pairs
    
    # store first 8 fields
    for ($i = 0; $i <= 7; $i++)
    {
        $row_first_fields[$row][$i] = $fields[$i];
    }
    
    @sub_field_array = split /;/, $misc;
    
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
        
        # Genbank embeds many sub-fields within the Dbxref sub-field....
        # the same key can be repeated multiple times with different values
        if ($key eq 'Dbxref')
        {
            @dbxref_array = split /\,/, $value;
            
            foreach $dbxref (@dbxref_array)
            {
                if ($dbxref =~ /(\w+):(.*)/)
                {
                    $key2   = $1;
                    $value2 = $2;

                    $key_hash{$key2}{$value2} = 1;
                    
                    if (!defined($key_counts_hash{$key2}))
                    {
                        $key_counts_hash{$key2} = 0;
                    }
                    $key_counts_hash{$key2} += 1;
                }
            }
        }
        else
        {
            $key_hash{$key}{$value} = 1;
            if (!defined($key_counts_hash{$key}))
            {
                $key_counts_hash{$key} = 0;
            }
            $key_counts_hash{$key} += 1;
        }
    }
    
    # store joined values for each row
    foreach $key (keys %key_hash)
    {
        $string = '';
        @value_array = sort {lc $a cmp lc $b} keys %{$key_hash{$key}};
        $string = join '|', @value_array;

        $row_misc_fields[$row]{$key} = $string;
        $seen_key_hash{$key} = 1;
    }
    
    $row++;
}
$num_rows = $row;

@misc_key_array = sort cmp_keys keys %seen_key_hash;


# print headers
printf "%s",   'Chromosome';      # chromosome name {chr1, chr2, etc.}
printf "\t%s", 'Feature_Source';  # annotation source {ENSEMBL,HAVANA}
printf "\t%s", 'Feature_Type';    # feature type {gene, transcrit, exon, etc.}
printf "\t%s", 'Start';           # integer-value (1-based)
printf "\t%s", 'End';             # integer-value (1-based ??)
printf "\t%s", 'Score';           # score (not used)
printf "\t%s", 'Strand';          # genomic strand {+,-}
printf "\t%s", 'Phase';           # genomics phase (codon register} {0,1,2}

# print expanded misc headers
for ($i = 0; $i < @misc_key_array; $i++)
{
    print "\t$misc_key_array[$i]";
}
printf "\n";


# print final table
for ($row = 0; $row < $num_rows; $row++)
{
#    # skip alternative assemblies
#    if (!($row_first_fields[$row] =~ /^chr/))
#    {
#        next;
#    }

    # print first 8 fields
    $chr = $row_first_fields[$row][0];
    
    # rename Genbank chromosomes
    $temp = $chr;
    $temp =~ s/\..*//;
    if (defined($chr_rename_hash{$temp}))
    {
        $chr = $chr_rename_hash{$temp};
    }
    
    ## strip "chr" from the beginning
    #$chr =~ s/^chr//g;
    
    print $chr;
    
    for ($i = 1; $i <= 7; $i++)
    {
        print "\t$row_first_fields[$row][$i]";
    }
    
    # print expanded misc fields
    if (defined($row_misc_fields[$row]))
    {
        for ($i = 0; $i < @misc_key_array; $i++)
        {
            $key = $misc_key_array[$i];

            $value = $row_misc_fields[$row]{$key};
            if (!defined($value))
            {
                $value = '';
            }

            print "\t$value";
        }
    }

    print "\n";
}
