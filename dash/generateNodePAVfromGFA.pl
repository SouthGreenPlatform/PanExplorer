#!/usr/bin/perl

use strict;
use warnings;
use Getopt::Long;

my %node_lengths;
my $gfa_file = $ARGV[0];
my $reference = $ARGV[1];
my $output_basename = $ARGV[2];
my $list_individuals = $ARGV[3]; # comma-separated list of individuals to include, if empty include all
my $chromosome = $ARGV[4];       # optional: chromosome of the reference to analyse (empty or "all" = all chromosomes)
my $chromosome_scope = $ARGV[6]; # optional: "reference" = the chromosome filter applies to the reference only (contig names
                                 # specific to each genome, e.g. bacteria); other genomes are taken whole
my $min_length_arg = $ARGV[5];   # optional: minimal size of the segments kept (bp): a number, or "auto:N" = the
                                 # smallest threshold among @auto_thresholds keeping at most N segments (default: 100)
my @auto_thresholds = (10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000);
my $min_length = 100;
my $min_length_mode = "fixed";
my $auto_max_segments = 0;
if (defined $min_length_arg && $min_length_arg =~ /^auto:(\d+)$/) {
    $min_length_mode = "auto";
    $auto_max_segments = $1;
} elsif (defined $min_length_arg && $min_length_arg =~ /^\d+$/) {
    $min_length = $min_length_arg;
}

# chromosome names compared without "chr"/"Chr"/"chromosome" prefix, leading zeros and ":start-end" suffix
# (so that "1", "chr1", "Chr01" designate the same chromosome in all genomes)
sub chrom_key {
    my $c = lc(defined $_[0] ? $_[0] : "");
    $c =~ s/:\d+-\d+$//;
    $c =~ s/^(chromosome|chrom|chr)[_\-]?//;
    $c =~ s/^0+(?=\d)//;
    return $c;
}
my $selected_key = (defined $chromosome && $chromosome ne "" && lc($chromosome) ne "all") ? chrom_key($chromosome) : "";

my @individuals_to_include;
my %inds_to_include;
if (defined $list_individuals && $list_individuals ne "") {
    @individuals_to_include = split(/,/, $list_individuals);
    foreach my $ind (@individuals_to_include) {
        $ind =~ s/^\s+|\s+$//g; # Trim whitespace
        $inds_to_include{$ind} = 1;
    }
}

my %paths;
my @reference_paths;   # [chromosome, nodes] of the reference, in the order of the GFA
my @all_reference_paths;   # same for all the chromosomes (automatic threshold, defined for the whole pangenome)
my $links = 0;
open(GFA, $gfa_file) or die "Cannot open pangenome.gfa: $!";
while(<GFA>) {
    my $type = substr($_, 0, 2);
    if ($type eq "L\t") {
        $links++;
        next;
    }
    chomp;
    if ($type eq "S\t") {
        # length of the sequence without copying it (millions of segments)
        my $t1 = index($_, "\t", 2);
        next if $t1 < 0;
        my $t2 = index($_, "\t", $t1 + 1);
        $t2 = length($_) if $t2 < 0;
        $node_lengths{substr($_, 2, $t1 - 2)} = $t2 - $t1 - 1;
        next;
    }
    next if $type ne "P\t";
    if (/^P\t([^\t]+)\t([^\t]+)/){
        my $path_name = $1;
        my $path_nodes = $2;
        my ($genome, $rest, $chrom) = split(/#/, $path_name, 3);
        $chrom = "" unless defined $chrom;

        if (! $inds_to_include{$genome}) {
            # Only consider paths for individuals in the include list (if provided
            next;
        }
        if ($genome eq $reference && $min_length_mode eq "auto") {
            push(@all_reference_paths, [$chrom, $path_nodes]);
        }
        if ($selected_key ne "" && chrom_key($chrom) ne $selected_key
            && !(defined $chromosome_scope && $chromosome_scope eq "reference" && $genome ne $reference)) {
            # only the selected chromosome
            next;
        }
        if ($genome eq $reference) {
            push(@reference_paths, [$chrom, $path_nodes]);
        }
        if (defined $paths{$genome}) {
            $paths{$genome} .= ",".$path_nodes;
        }
        else{
            $paths{$genome} = $path_nodes;
        }
    }
}   
close(GFA);

my $nb_nodes_graph = scalar keys(%node_lengths);

# automatic threshold, the same for the whole pangenome (whatever the chromosome analysed): smallest size
# keeping at most $auto_max_segments segments of the reference on each chromosome (i.e. on the largest one)
if ($min_length_mode eq "auto") {
    my %nb_above;   # chromosome -> number of segments longer than each threshold
    foreach my $reference_path (@all_reference_paths) {
        my $key = chrom_key($reference_path->[0]);
        $nb_above{$key} = [(0) x scalar(@auto_thresholds)] unless exists $nb_above{$key};
        my $counts = $nb_above{$key};
        foreach my $node (split(/,/, $reference_path->[1])) {
            $node =~ s/[+-]$//;
            next unless exists $node_lengths{$node};
            my $length = $node_lengths{$node};
            for (my $i = 0; $i < @auto_thresholds; $i++) {
                last if $length <= $auto_thresholds[$i];
                $counts->[$i]++;
            }
        }
    }
    @all_reference_paths = ();
    $min_length = $auto_thresholds[-1];
    for (my $i = 0; $i < @auto_thresholds; $i++) {
        my $threshold = $auto_thresholds[$i];
        my $n = 0;
        foreach my $counts (values %nb_above) { $n = $counts->[$i] if $counts->[$i] > $n; }
        if ($n <= $auto_max_segments) {
            $min_length = $threshold;
            last;
        }
    }
}



my %node_positions;
my @nodes_in_path;
my @valid_nodes;
my %node_series;
my %strand_of_node;
my %strand_of_node_for_reference;
my %pav;
my $count = 0; 
my $offset = 0;   # cumulative position (all selected chromosomes end to end), used by the GFA viewer
open(NODE_POS, ">$output_basename.node_positions.tsv");
print NODE_POS "Node\tStart\tEnd\tChrom\n";
foreach my $reference_path (@reference_paths) {
    my ($chrom, $chrom_nodes) = @$reference_path;
    my $position = 0;   # position on this chromosome
    foreach my $node (split(/,/, $chrom_nodes)) {
        my $strand = "+";
        if ($node =~ /\+$/) {
            $strand = "+";
        } elsif ($node =~ /-$/) {
            $strand = "-";
        }
        $node =~ s/[+-]//;  # Remove orientation if present
        push(@nodes_in_path, $node);
        $strand_of_node{$node} = "+";
        $strand_of_node_for_reference{$node} = $strand;
        if (exists $node_lengths{$node}) {
            my $length=$node_lengths{$node};

            if ($length > $min_length) {
            #if ($length > 1) {
                $count++;
                my $node_name = $count."_".$node;
                push(@valid_nodes, $node);
                $node_lengths{$node_name} = $length;
                my $start = $position + 1;  
                my $end = $position + $length;
                print NODE_POS "$node_name\t$start\t$end\t$chrom\n";
                my $cumulative_start = $offset + $start;
                my $cumulative_end = $offset + $end;
                $node_positions{$node} = "$cumulative_start,$cumulative_end";
                $node_series{$reference} .= "$cumulative_start,$cumulative_end|";
                $pav{$node}{$reference} = $strand.$length;
            }
            $position += $length; 
            # Node exists in the GFA, length already recorded
        } 
    }
    $offset += $position;
}
close(NODE_POS);

# stats: segments and links of the whole graph, segments kept (selected chromosome, size > threshold),
# threshold (bp), threshold mode (auto / fixed), total length of the kept segments
my $kept_length = 0;
foreach my $node (@valid_nodes) { $kept_length += $node_lengths{$node}; }
open(STATS,">$output_basename.stats.txt");
print STATS "$nb_nodes_graph,$links,".scalar(@valid_nodes).",$min_length,$min_length_mode,$kept_length\n";
close(STATS);
my @list_colors= ("#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231", "#911eb4", "#46f0f0", "#f032e6", "#bcf60c", "#fabebe", "#008080", "#e6beff", "#9a6324", "#fffac8", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#000075", "#808080", "#ffffff", "#000000");

#print scalar @valid_nodes;


foreach my $path_name (sort keys %paths) {
    

    my $path_nodes = $paths{$path_name};
    my @nodes_in_path = split(/,/, $path_nodes);
    my $current_position = 0;
    my @positions;
    my %has_this_node;
    foreach my $node(@nodes_in_path) {
        my $node_simple = $node;
        $node_simple =~ s/[+-]//;
        
        if (exists $strand_of_node{$node_simple}) {
            my $strand = "";
            if ($node =~ /\+$/) {
                $strand = "+";
            } elsif ($node =~ /-$/) {
                $strand = "-";
            }

            my $strand_ref = $strand_of_node_for_reference{$node_simple};
            my $newstrand;
            if ($strand_ref eq $strand) {
                $newstrand = "+";
            } else {
                $newstrand = "-";
            }
            # Remove orientation if present
            $node =~ s/[+-]//;
            $strand_of_node{$node} = $newstrand;
            if (exists $node_lengths{$node}) {
                $has_this_node{$node} = 1;   
            } 
        }
        
          
    }
    foreach my $node(@valid_nodes) {
        if (exists $has_this_node{$node}) {
        #if (2>1){ 
            my $length = $node_lengths{$node};
            my $strand = $strand_of_node{$node};
            $pav{$node}{$path_name} = $strand.$length;
            my $node_position = $node_positions{$node};
            $node_series{$path_name} .= "$node_position|";
        } 
    }
}
open(VALID, ">$output_basename.node_pav.tsv");
open(VALID2, ">$output_basename.node_pav.binary.csv");
print VALID "Node";
print VALID2 "";
foreach my $path_name (sort keys %paths) {
    print VALID "\t$path_name";
    print VALID2 ",$path_name";
}
print VALID "\n";
print VALID2 "\n";
my $count = 0;
foreach my $node(@nodes_in_path) {
    #print "$node\n";
    if (exists $pav{$node}) {
        $count++;
        print VALID $count."_".$node;
        print VALID2 $count."_".$node;
        foreach my $path_name (sort keys %paths) {
            if (exists $pav{$node}{$path_name}) {
                print VALID "\t".$pav{$node}{$path_name};
                print VALID2 ",1";
            } else {
                print VALID "\t0";
                print VALID2 ",0";
            }
        }
        print VALID "\n";   
        print VALID2 "\n";
    }
}
close(VALID);
close(VALID2);


open(SEGX, ">$output_basename.segments_x.txt");
open(SEGY, ">$output_basename.segments_y.txt");
my $num_ind = 0;
#foreach my $path_name (sort keys %node_series) {
foreach my $path_name(@individuals_to_include){
    $num_ind++;
    #print "$path_name\n";
    
    if (exists $node_series{$path_name}) {

        print SEGX $path_name."###";
        print SEGY $path_name."###";

        my $previous_position = 0;
        my $concat = "";
        my @list_nodes = split(/\|/, $node_series{$path_name});
        foreach my $node(@list_nodes) {
            my ($start, $end) = split(/,/, $node);
            
            my $gap = $start - $previous_position;
            $concat .= "$node,";
            if ($gap < 1000 ) {
            #if ($gap < 50 ) {
                
                my @pos = split(/,/, $concat);
                my $first = $pos[0];
                my $last = $pos[-1];
                #print "$node small $first $last\n";
            }
            else{
                
                my @pos = split(/,/, $concat);
                my $first = $pos[0];
                print SEGX "$first,$previous_position,None,";
                print SEGY "$num_ind,$num_ind,None,";
                $concat = "$node,";
            }
            
            $previous_position = $end;
        }
        # Finalisation of the last segment
        my @pos = split(/,/, $concat);
        my $first = $pos[0];
        print SEGX "$first,$previous_position,None,";
        print SEGY "$num_ind,$num_ind,None,";

        print SEGX "\n";
        print SEGY "\n";
    }
    
}
close(SEGX);
close(SEGY);

