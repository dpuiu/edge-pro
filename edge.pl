#!/usr/bin/perl

die <<ENDARGS
Usage
    $0 <-g genome> <-p ptt> <-r rnt> <-u reads>
# [OMP_NUM_THREADS=n] PATH/edge.pl <-g genome> <-p ptt> <-r rnt> <-u reads> [-v reads2, if paired-end] [-m minInsert] [-M maxInsert] [-t bowtie threads] [-s path to Source code] [-o prefix of Output files] [-w window] [-i initial transcription site window] [-x similarity] [-l read length] [-c minimum coverage] [-n count type: 0-partial count (default), 1-random count] [-h]
ENDARGS
    unless $#ARGV >= 0; 

use warnings;
use strict;
use Switch;

#####Default values
my $genome="none";
my $ptt="none";
my $rnt="none";
my $reads="none";
my $reads2="none";
my $threads=1;
my $sourceDir=".";
my $prefix="out";
my $minins=0;
my $maxins=500;
my $window = 100;
my $utr = 40;
my $similarity = 0.15;
my $read_length = 0;
my $min_cov = 3;
my $count_type = 0;

#####Process input files and parameters.
my $num_inputs=$#ARGV+1;
for(my $i=0;$i<$num_inputs;$i++){
    my $input=$ARGV[$i];
    $i++;
    processInput($input,$i,$num_inputs);
}

#####Define file names.
my $readLength=$prefix.".readLength";
my $genomeSize=$prefix.".genomeSize";
my $chrNum = $prefix.".chrNum";
my $alignment = $prefix.".alignments";
my $index = $prefix.".index";
my $rRNA_counts = $prefix.".rRNA.numberReads";
my $numReads = $prefix.".numberReads";
my $rpkmReads = $prefix.".rpkm.numberReads";

#####Check that all required files exist.
checkFile($genome);
checkFile($ptt);
checkFile($rnt);
checkFile($reads);

print "PREPROCESSING:\n";
print "Getting sizes\n";
#####read length
if($read_length==0){
    readLength($reads);
}
else{
    open(READ,">$readLength")
	|| die "can't open file for writing read length\n";
    print READ "$read_length\n";
    close(READ);
}
#####chromosomes and plasmids lengths, and total number of chromosomes/plasmids
my $chr_num=genomeSize($genome);
open(CHR,">$chrNum")
    || die "can't open $chrNum file\n";
print CHR "$chr_num\n";
close(CHR);
#####preprocess ptt and rnt files
print "Combining ptt and rnt files\n";
geneToCoords($ptt,$genomeSize,$prefix);
geneToCoords($rnt,$genomeSize,$prefix);
for(my $i=0;$i<$chr_num;$i++){
    my $ptt_name=$prefix.".ptt_".$i;
    my $rnt_name=$prefix.".rnt_".$i;
    my $out_name=$prefix.".genes_".$i;
    if(-e $rnt_name){
	if(-e $ptt_name){
	    combine($ptt_name,$rnt_name,$out_name);
	}
	else{
	    system("cp $rnt_name $out_name");
	}
    }
    else{
	if(-e $ptt_name){
	    system("cp $ptt_name $out_name");
	}
    }
}
#####alignments
print "\nALIGNING READS TO GENOME\n";
system("$sourceDir/bowtie2-build $genome $index");
if($count_type==1){
    if($reads2 eq "none"){
	system("$sourceDir/bowtie2 -x $index -U $reads -k 1 -p $threads -S $alignment");
    }
    else{
	system("$sourceDir/bowtie2 -I $minins -X $maxins -x $index -1 $reads -2 $reads2 -k 1 -p $threads -S $alignment");
    }
}
else{
    if($reads2 eq "none"){
	system("$sourceDir/bowtie2 -x $index -U $reads -k 10 -p $threads -S $alignment");
    }
    else{
	system("$sourceDir/bowtie2 -I $minins -X $maxins -x $index -1 $reads -2 $reads2 -k 10 -p $threads -S $alignment");
    };
}
print "\nPROCESSING ALIGNMENTS\n";
print "Calculating per base coverage...\n";
system("$sourceDir/count $alignment $prefix $readLength $genomeSize");
for(my $i=0;$i<$chr_num;$i++){
    my $file1=$prefix.".uniqueCounts_".$i;
    my $file2=$prefix.".multipleCounts_".$i;
    my $outFile=$prefix.".counts_".$i;
    addColumns($file1,$file2,2,2,$outFile);
}
#####rpkm
print "\nCALCULATING RPKM\n";
my $rRNA_reads=0;
for(my $i=0;$i<$chr_num;$i++){
    my $num;
    my $rRNA=$prefix.".rRNA_".$i;
    my $cov=$prefix.".counts_".$i;
    if(-e $rRNA){
	$num=rRNA_coverage($rRNA,$cov,$readLength);
	$rRNA_reads+=$num;
    }
}
open(RIBO,">$rRNA_counts")
    || die "can't open $rRNA_counts for writing\n";
print RIBO $rRNA_reads;
close(RIBO);
open(TOTAL,"$numReads")
    || die "can't open $numReads\n";
my $total=<TOTAL>;
close(TOTAL);
my $numberRpkmReads=$total-$rRNA_reads;
open(RPKM,">$rpkmReads")
    || die "can't open $rpkmReads for writing\n";
print RPKM $numberRpkmReads;
close(RPKM);
for(my $i=0;$i<$chr_num;$i++){
    my $coords=$prefix.".genes_".$i;
    my $adjustedCoords=$prefix.".adjustedGenes_".$i;
    adjustCoords($coords,$adjustedCoords);
    my $counts=$prefix.".counts_".$i;
    my $outFile=$prefix.".rpkm_".$i;
    coverage($counts,$adjustedCoords,$window,$utr,$similarity,$readLength,$rpkmReads,$outFile,$min_cov);
}
#####cleaning
print "\nREMOVING TEMPORARY FILES...\n";
for(my $i=0;$i<$chr_num;$i++){
    my $temp;
    $temp=$prefix.".adjustedGenes_".$i; 
    if(-e $temp){
	system("rm $temp");
    }
    $temp=$prefix.".ptt_".$i;
    if(-e $temp){
	system("rm $temp");
    }
    $temp=$prefix.".rnt_".$i;
    if(-e $temp){
	system("rm $temp");
    }
    $temp=$prefix.".rRNA_".$i;
    if(-e $temp){
	system("rm $temp");
    }
}
##########END of main program

sub processInput{
    switch($_[0]){
        case "-g" {if(checkParity($_[1],$_[2])){$genome=$ARGV[$_[1]]}}
        case "-p" {if(checkParity($_[1],$_[2])){$ptt=$ARGV[$_[1]]}}
        case "-r" {if(checkParity($_[1],$_[2])){$rnt=$ARGV[$_[1]]}}
        case "-u" {if(checkParity($_[1],$_[2])){$reads=$ARGV[$_[1]]}}
        case "-v" {if(checkParity($_[1],$_[2])){$reads2=$ARGV[$_[1]]}}
        case "-m" {if(checkParity($_[1],$_[2])){$minins=$ARGV[$_[1]]}}
        case "-M" {if(checkParity($_[1],$_[2])){$maxins=$ARGV[$_[1]]}}
        case "-t" {if(checkParity($_[1],$_[2])){$threads=$ARGV[$_[1]]}}
        case "-s" {if(checkParity($_[1],$_[2])){$sourceDir=$ARGV[$_[1]]}}
        case "-o" {if(checkParity($_[1],$_[2])){$prefix=$ARGV[$_[1]]}}
        case "-w" {if(checkParity($_[1],$_[2])){$window=$ARGV[$_[1]]}}
        case "-i" {if(checkParity($_[1],$_[2])){$utr=$ARGV[$_[1]]}}
        case "-x" {if(checkParity($_[1],$_[2])){$similarity=$ARGV[$_[1]]}}
	case "-l" {if(checkParity($_[1],$_[2])){$read_length=$ARGV[$_[1]]}}
	case "-c" {if(checkParity($_[1],$_[2])){$min_cov=$ARGV[$_[1]]}}
	case "-n" {if(checkParity($_[1],$_[2])){$count_type=$ARGV[$_[1]]}}
	case "-h" {printHelp();die "\n"}
        else {die "Unknown parameter $_[0]\n"}
    }
}

sub checkParity{
    if($_[0]<$_[1]){
	1;
    }
    else{
	0;
    }
}

sub checkFile{
    my $id;
    switch($_[0]){
	case "$genome" {$id="genome"}
	case "$ptt" {$id="ptt"}
	case "$rnt" {$id="rnt"}
	case "$reads" {$id="reads"}
    }
    if($_[0] eq "none"){
	die "$id file is missing in the input.\n";
    }
    if(!(-e $_[0])){
	die "$id file does not exist.\n";
    }
}

sub readLength{
    open(FILE,"$_[0]")
        || die "can't open $_[0]\n";
    my $sum=0;
    my $count=1000;
    for(my $i=0;$i<$count;$i++){
        if(!eof(FILE)){
            <FILE>;
            my $record=<FILE>;
            chomp($record);
            my $len=length($record);
            $sum+=$len;
        }
        else{
            $count=$i;
            $i=1000;
        }
    }
    close(FILE);
    my $average=$sum/$count;
    my $rounded_average=sprintf("%.0f",$average);
    open(OUT,">$readLength")
        || die "can't open $readLength for writing\n";
    print OUT "$rounded_average\n";
    close(OUT);
}

sub getIdFromGenome{
    my @arr=split(" ",$_[0]);
    my @part=split(/|/,$arr[0]);
    my $len=scalar(@part);
    my $start=0;
    my $flag=0;
    my $id;
    for(my $i=0;$i<$len;$i++){
	if($part[$i] eq "|"){
	    my $l=$i-$start;
	    $id=substr($arr[0],$start,$l);
	    $start=$i+1;
	    $flag=1;
	}
    }
    if($flag==0){
	$id=substr($arr[0],1);
    }
    return $id;
}

sub genomeSize{
    $chr_num=1;
    open(OUT,">$genomeSize")
	|| die "can't open $genomeSize for writing\n";
    open(FILE,"$_[0]")
	|| die "can't open $_[0]\n";
    my $record=<FILE>;
    my $id;
    $id=getIdFromGenome($record);
    my $count=0;
    while($record=<FILE>){
	if($record !~ /^>/){
	    chomp($record);
	    my $len=length($record);
	    $count+=$len;
	}
	else{
	    print OUT "$id\t$count\n";
	    $chr_num++;
	    $count=0;
	    $id=getIdFromGenome($record);
	}
    }
    close(FILE);
    print OUT "$id\t$count\n";
    close(OUT);
    return $chr_num;
}

sub geneToCoords{
    my $i=0;
    my $record;
    my %order=();
    my @arr;
    my @arr1;
    my $gene;
    my $id;
    open(CHR,"$_[1]")
    || die "can't open $_[1]\n";
    while($record=<CHR>){
	my @arr=split(" ",$record);
	$order{$i}=$arr[0];
	$i++;
    }
    close(CHR);

    my $num=0;
    if($_[0] eq "$ptt"){
	$gene=".ptt_";
    }
    else{
	$gene=".rnt_";
    }
    my $name=$_[2].$gene.$num;
    my $chr=$order{$num};
    open(COORDS,">$name")
	|| die "can't open file for writing ptt coordinates\n";
    my $ribo=$_[2].".rRNA_".$num;
    open(RIBO,">$ribo")
	|| die "can't open $ribo for writing\n";
    open(FILE,"$_[0]")
	|| die "can't open $_[0]\n";
    for($i=0;$i<3;$i++){
	<FILE>;
    }
    while($record=<FILE>){
	if($record =~ /^\D/){ #start of new chromosome
	    if($record =~ /\S/){ #line is not blank
		close(COORDS);
		<FILE>;
		<FILE>;
		$num++;
		if($_[0] eq "$ptt"){
		    $gene=".ptt_";
		}
		else{
		    $gene=".rnt_";
		}
		$name=$_[2].$gene.$num;
		open(COORDS,">$name")
		    || die "can't open file for writting ptt coordinates\n";
		close(RIBO);
		$ribo=$_[2].".rRNA_".$num;
		open(RIBO,">$ribo")
		    || die "can't open $ribo file for writing\n";
		$chr=$order{$num};
	    }
	}
	else{
	    @arr=split(" ",$record);
	    my $len=scalar(@arr);
	    if($len>1){
		@arr1=split(/\.\./,$arr[0]);
		my $dif=$arr1[1]-$arr1[0]+1;
		if($_[0] eq "$ptt"){ #processing ptt file
		    print COORDS "$arr1[0]     $arr1[1]     $dif     $arr[1]     $chr     CDS     $arr[5]\n";
		}
		else{ #processing rnt file
		    if($len<10){
			$id="rna";
		    }
		    else{
			if($arr[9] eq "ribosomal"){
			    $id="rRNA";
			}
			elsif($arr[9] eq "tRNA"){
			    $id="tRNA";
			}
			else{
			    $id="rna";
			}
		    }
		    print COORDS "$arr1[0]     $arr1[1]     $dif     $arr[1]     $chr     $id     $arr[5]\n";
		    if($id eq "rRNA"){
			print RIBO "$arr1[0]     $arr1[1]     $dif     $arr[1]     $chr     $id     $arr[5]\n";
		    }
		}
	    }
	}
    }
    close(FILE);
    close(COORDS);
    close(RIBO);
}

sub combine{
    my $i=0;
    my $rnt_record;
    my $ptt_record;
    my @arr_rnt;
    my @arr_ptt;
    my @combined;
    open(RNT,"$_[1]")
	|| die "can't open $_[1]";
    open(PTT,"$_[0]")
	|| die "can't open $_[0]";
    $ptt_record=<PTT>;
    @arr_ptt=split(" ",$ptt_record);
    while($rnt_record=<RNT>){
	@arr_rnt=split(" ",$rnt_record);
	while($arr_ptt[0]<$arr_rnt[0]){
	    $combined[$i]=$ptt_record;
	    if(!eof(PTT)){
		$ptt_record=<PTT>;
		@arr_ptt=split(" ",$ptt_record);
	    }
	    else{
		$arr_ptt[0]=100000000;
	    }
	    $i++;
	}
	$combined[$i]=$rnt_record;
	$i++;
    }
    close(RNT);
    if($arr_ptt[0]<100000000){ #print last ptt_record that was compared to rnt_record above, if not reached eof(PTT)
	$combined[$i]=$ptt_record;
	$i++;
    }
    while($ptt_record=<PTT>){
	$combined[$i]=$ptt_record;
	$i++;
    }
    close(PTT);
#Remove protein coding genes that overlap rRNAs/tRNAs on the same strand.
    my @arr1;
    my @arr2;
    my $j;
    open(OUT,">$_[2]")
	|| die "can't open $_[2] for writing\n";
    @arr1=split(" ",$combined[0]);
    for($j=1;$j<$i;$j++){
	@arr2=split(" ",$combined[$j]);
	if($arr2[0]<$arr1[1]){ #overlapping genes
	    if($arr2[3] eq $arr1[3]){ # same strand
		if(($arr1[5] eq "tRNA") || ($arr1[5] eq "rRNA")){ #the first gene is tRNA/rRNA, so ignore the second gene
		    $combined[$j]=$combined[$j-1]; #set up for the next iteration
		}
		elsif(($arr2[5] eq "tRNA") || ($arr2[$j][5] eq "rRNA")){ #the second gene is tRNA/rRNA, so ignore the first gene
                    @arr1=split(" ",$combined[$j]);
		}
		else{ #need to keep both genes
		    print OUT $combined[$j-1];
		    @arr1=split(" ",$combined[$j]); #set up for the next iteration
		}
	    }
	}
	else{
	    print OUT $combined[$j-1];
	}
    }
    print OUT $combined[$j-1];
    close(OUT); 
}

sub addColumns{
    open(OUT,">$_[4]")
	|| die "can't open $_[4] file for writing\n";
    open(FILE1,"$_[0]")
	|| die "can't open $_[0]\n";
    open(FILE2,"$_[1]")
	|| die "can't open $_[1]\n";
    while(my $record1=<FILE1>){
	my @arr1=split(" ",$record1);
	if(eof(FILE2)){
	    print OUT "$arr1[0]     $arr1[$_[2]-1]\n";
	}
	else{
	    my $record2=<FILE2>;
	    my @arr2=split(" ",$record2);
	    my $sum=$arr1[$_[2]-1]+$arr2[$_[3]-1];
	    print OUT "$arr1[0]     $sum\n";
	}
    }
    close(FILE1);
    while(my $record2=<FILE2>){
	my @arr2=split(" ",$record2);
	print OUT "$arr2[0]     $arr2[$_[3]-1]\n";
    }
    close(FILE2);
    close(OUT);
}

sub rRNA_coverage{
    my %base=();
    my $read;
    my $sum=0;
    my $numberReads;
    open(COV,"$_[1]")
	|| die "can't open $_[1]\n";
    while(<COV>){
	my @arr=split(" ",$_);
	$base{$arr[0]}=$arr[1];
    }
    close(COV);
    open(RIBO,"$_[0]")
	|| die "can't open $_[0]\n";
    if(eof(RIBO)){
    }
    else{
	while(my $record=<RIBO>){
	    my @arr=split(" ",$record);
	    for(my $i=$arr[0];$i<=$arr[1];$i++){
		$sum+=$base{$i};
	    }
	}
    }
    close(RIBO);
    open(READ,"$_[2]")
	|| die "can't open $_[2]\n";
    $read_length=<READ>;
    my @arr=split(" ",$read_length);
    $read=$arr[0];
    close(READ);
    $numberReads=$sum/$read;
    my $rounded_numberReads=sprintf("%.0f",$numberReads);
    return $rounded_numberReads;
}

sub adjustCoords{
    my $record;
    my $record2;
    my @arr1;
    my @arr2;
    my $start1;
    my $end1;
    my $start2;
    my $i;
    open(COORDS,"$_[0]")
	|| die "can't open $_[0]\n";
    my $tempFile=$_[1];
    open(TEMP,">$tempFile")
	|| die "can't open $tempFile file for writing\n";
    $record=<COORDS>;
    @arr1=split(" ",$record);
    $start1=$arr1[0];
    $end1=$arr1[1];
    while($record2=<COORDS>){
	@arr2=split(" ",$record2);
	$start2=$arr2[0];
	if($end1>$start2){ #overlapping genes                                                                                                 
	    $end1=$start2-1;
	    $start2=$arr1[1]+1;
	}
	for($i=0;$i<6;$i++){
	    printf TEMP "%-14s",$arr1[$i];
	}
	printf TEMP "%-25s",$arr1[6];
	printf TEMP "%-14s %-14s",$start1,$end1;
	print TEMP "\n";
	for($i=0;$i<7;$i++){
	    $arr1[$i]=$arr2[$i];
	}
	$start1=$start2;
	$end1=$arr2[1];
    }
    close(COORDS);
    for($i=0;$i<6;$i++){
	printf TEMP "%-14s",$arr1[$i];
    }
    printf TEMP "%-25s",$arr1[6];
    printf TEMP "%-14s %-14s",$start1,$end1;
    print TEMP "\n";
    close(TEMP);
}

sub coverage{
    my $i;
    my $case; #denotes whether there is $window length on both sides of the overlapping part (0: both sides; 1: only before overlap; 2: only after overlap; 3: none)
    my $status=0; #it changes to 1 only when a gene is contained within another gene, so both genes are printed in the same iteration and no gene needs to be printed in the next iteration

    my $start;
    my $end;
    my $c1;
    my $c2;
    my $overlapLength;

    my $window=$_[2];
    my $utr=$_[3];
    my $similarity=$_[4];
    my $read_length;
    open(READ,"$_[5]")
	|| die "can't open $_[5]\n";
    $read_length=<READ>;
    close(READ);
    my $total_reads;
    open(NUMBER,"$_[6]")
	|| die "can't open $_[6]\n";
    $total_reads=<NUMBER>;
    close(NUMBER);
    my $min_cov=$_[8];

    my %hash=();  #$hash{position}=count
    my $record1;  #line j from adjusted coords file
    my $record2;  #line (j+1) from adjusted coords file
    my @arr1;     #split $record1
    my @arr2;     #split $record2

    my $overlap;
    my $nonOverlap;
    my $utr1;
    my $utr2;
    my $window1;
    my $window2;
    my $overlapPrevious;
    my $utrPrevious;

    my $sum1;
    my $sum2;
    my $cov1;
    my $cov2;
    my $rounded_cov1;
    my $rounded_cov2;
    my $number_reads1;
    my $number_reads2;
    my $rounded_num_reads1;
    my $rounded_num_reads2;
    my $rpkm1;
    my $rpkm2;
    my $rounded_rpkm1;
    my $rounded_rpkm2;
    my $ratio1;
    my $ratio2;
        
    open(COUNTS,"$_[0]")
	|| die "can't open $_[0]";
    while($record1=<COUNTS>){
	@arr1=split(" ",$record1);
	$hash{$arr1[0]}=$arr1[1];
    }
    close(COUNTS);

    open(OUT,">$_[7]")
	|| die "can't open $_[7] for writing\n";
    printf OUT "%-20s %15s %15s %15s %15s %15s\n\n","gene_ID","start_coord","end_coord","average_cov","#reads","RPKM";
    open(COORDS,"$_[1]")
	|| die "can't open $_[1]\n";
    $record1=<COORDS>;
    @arr1=split(" ",$record1);
    $overlapPrevious=0; #sum of per-base-coverage for bases overlapping the previous gene
    $utrPrevious=0;     #sum of per-base-coverage for utr bases coming from the previous gene
    while($record2=<COORDS>){
	if($status==1){ #info about previous gene is already printed, so get the next gene
	    $record1=$record2;
	    @arr1=split(" ",$record1);
	    $record2=<COORDS>;
	    @arr2=split(" ",$record2);
	    $status=0;
	}
	@arr2=split(" ",$record2); 
	if($arr1[1]<$arr2[0]){  #no overlap at the end of the first gene
	    my $nonOverlap=0;  #non-overlapping part of the gene
	    for($i=$arr1[7];$i<=$arr1[1];$i++){
		$nonOverlap+=$hash{$i};
	    }
	    $sum1=$overlapPrevious+$nonOverlap;
	    $cov1=$sum1/$arr1[2];  #$arr1[2]=length of gene
	    $rounded_cov1=sprintf("%.1f",$cov1);
	    $number_reads1=$sum1/$read_length;
	    $rounded_num_reads1=sprintf("%.0f",$number_reads1);
	    if($rounded_cov1>$min_cov){
		$rpkm1=($rounded_num_reads1*1000000000)/($arr1[2]*$total_reads);
		$rounded_rpkm1=sprintf("%.0f",$rpkm1);
	    }
	    else{
		$rounded_rpkm1=0;
	    }
	    printf OUT "%-20s %15d %15d %15s %15s %15s\n",$arr1[6],$arr1[0],$arr1[1],$rounded_cov1,$rounded_num_reads1,$rounded_rpkm1;
            #set up variables that carry over to the next gene:
	    $overlapPrevious=0;
	    $record1=$record2;
	    @arr1=split(" ",$record1);
	} #end of "no overlap at the end of the first gene"
	elsif($arr2[1]<=$arr1[1]){ #next gene is contained in current gene
	    my $overlap=0;
	    for($i=$arr2[0];$i<=$arr2[1];$i++){ #overlap coverage	    
		$overlap+=$hash{$i};
	    }

	    my $nonOverlap1=0;
	    my $nonOverlap2=0;
	    for($i=$arr1[7];$i<$arr2[0];$i++){
		$nonOverlap1+=$hash{$i};
	    }
	    for($i=($arr2[1]+1);$i<=$arr1[8];$i++){
		$nonOverlap2+=$hash{$i};
	    }

            #check if there is $window length before contained gene
	    if(($arr2[0]-$window)>$arr1[7]){ #adjust for utr; check if $window length is left on the first gene before contained gene
		$case=0; #$case=0 : there is $window length on both sides of contained gene (but still need to check length after contained gene)
	    }
	    else{
		$case=2; #$case=2 : there is $window size only after contained gene (but still need to check length after contained gene
	    }
	    #check if there is $window length after contained gene
	    if(($arr2[1]+$window)>=$arr1[8]){ #adjust for utr; check if $window length is not left on the first gene after contained gene
		if($case==0){
		    $case=1; #$case=1 : there is $window size only before contained gene
		}
		else{
		    $case=3; #$case=3 : there is no $window size on either side of contained gene
		}
	    }

	    $window1=0;
	    $window2=0;
	    $start=$arr2[0]-$window;
	    if($start<$arr1[7]){
		$start=$arr1[7];
	    }
	    $end=$arr2[1]+$window;
	    if($end>$arr1[8]){
		$end=$arr1[8];
	    }

	    my $length1=0;
	    my $length2=0;
	    for($i=$start;$i<$arr2[0];$i++){
		$window1+=$hash{$i};
		$length1++;
	    }
	    for($i=($arr2[1]+1);$i<=$end;$i++){
		$window2+=$hash{$i};
		$length2++;
	    }

	    if($window==0){
		$c1=0;
		$c2=0;
	    }
	    else{
		if($case==0){
		    $c1=($window1+$window2)/(2*$window)
		}
		elsif($case==1){
		    $c1=$window1/$window;
		}
		elsif($case==2){
		    $c1=$window2/$window;
		}
		else{ #there is no window size on either end of contained gene
		    if(($length1==0) && ($length2==0)){  #contained gene has exact same coordinates as the first gene
			$c1=1;
		    }
		    else{
			$c1=($window1+$window2)/($length1+$length2);
		    }
		}
	    }

	    my $expectedOverlap=$c1*$arr2[2]; #if coverage of gene1 is $ratio1, the expected coverage of gene1 in the overlapping region is $expectedOverlap
	    my $max=(1+$similarity)*$expectedOverlap; #allow for some variability in coverage of gene1
	    if($overlap<=$max){ #contained gene is not expressed
		$sum1=$overlapPrevious+$nonOverlap1+$overlap+$nonOverlap2;
		$sum2=0;
	    }
	    else{ #contained gene is expressed
		$sum2=$overlap-$expectedOverlap;
		$sum1=$overlapPrevious+$nonOverlap1+$expectedOverlap+$nonOverlap2;
	    }
	    $cov1=$sum1/$arr1[2];
	    $cov2=$sum2/$arr2[2];
	    $rounded_cov1=sprintf("%.1f",$cov1);
	    $rounded_cov2=sprintf("%.1f",$cov2);
	    $number_reads1=$sum1/$read_length;
	    $number_reads2=$sum2/$read_length;
	    $rounded_num_reads1=sprintf("%.0f",$number_reads1);
	    $rounded_num_reads2=sprintf("%.0f",$number_reads2);
	    if($rounded_cov1>$min_cov){
		$rpkm1=($rounded_num_reads1*1000000000)/($arr1[2]*$total_reads);
		$rounded_rpkm1=sprintf("%.0f",$rpkm1);
	    }
	    else{
		$rounded_rpkm1=0;
	    }
	    if($rounded_cov2>$min_cov){
		$rpkm2=($rounded_num_reads2*1000000000)/($arr2[2]*$total_reads);
		$rounded_rpkm2=sprintf("%.0f",$rpkm2);
	    }
	    else{
		$rounded_rpkm2=0;
	    }
	    printf OUT "%-20s %15d %15d %15s %15s %15s\n",$arr1[6],$arr1[0],$arr1[1],$rounded_cov1,$rounded_num_reads1,$rounded_rpkm1;
	    printf OUT "%-20s %15d %15d %15s %15s %15s\n",$arr2[6],$arr2[0],$arr2[1],$rounded_cov2,$rounded_num_reads2,$rounded_rpkm2;
            $status=1;

            #set up variables that carry over to the next gene:
	    $overlapPrevious=0;
	    $utrPrevious=0;
	} #end of "contained gene"
	else{ #overlapping genes
	    my $nonOverlap=0;
	    for($i=$arr1[7];$i<$arr2[0];$i++){
		$nonOverlap+=$hash{$i};
	    }
	    $overlapLength=0;
	    my $overlap=0;
	    for($i=$arr2[0];$i<=$arr1[1];$i++){
		$overlap+=$hash{$i};
		$overlapLength++;
	    }

	    #check if there is $window length on the first gene before the second gene starts
	    if(($arr2[0]-$window)>$arr1[7]){ #adjust for utr; check if $window length is left on the first gene
		$case=0; #$case=0 : there is $window length on both genes (but still need to check length on the second gene)
	    }
	    else{
		$case=2; #$case2=0 : there is $wondow size only on the second gene (but still need to check length on the second gene
	    }
	    #check if there is $window length on the second gene after the first gene ends
	    if(($arr1[1]+$window)>$arr2[8]){ #adjust for utr; check if $window length is not left on the second gene
		if($case==0){
		    $case=1; #$case=1 : there is $window size only on the first gene
		}
		else{
		    $case=3; #$case=3 : there is no $window size on either gene
		}
	    }

	    my $window1=0;
	    my $window2=0;
	    $start=$arr2[0]-$window;
	    if($start<$arr1[7]){
		$start=$arr1[7];
	    }
	    $end=$arr1[1]+$window;
	    if($end>$arr2[8]){
		$end=$arr2[8];
	    }

	    my $length1=0;
	    my $length2=0;
	    for($i=$start;$i<$arr2[0];$i++){
		$window1+=$hash{$i};
		$length1++;
	    }
	    for($i=($arr1[1]+1);$i<=$end;$i++){
		$window2+=$hash{$i};
		$length2++;
	    }

	    if($case==0){
		if(($window1+$window2)==0){
		    $c1=0;
		    $c2=0;
		}
		else{
		    $ratio1=$window1/($window1+$window2);
		    $c1=$overlap*$ratio1;
		    $ratio2=$window2/($window1+$window2);
		    $c2=$overlap*$ratio2;
		}
	    }
	    elsif($case==1){
		if($window==0){
		    $c1=0;
		    $c2=0;
		}
		else{
		    $c1=($window1/$window)*$overlapLength;
		    if($c1>$overlap){
			$c1=$overlap;
		    }
		    $c2=$overlap-$c1;
		}
	    }
	    elsif($case==2){
		if($window==0){
		    $c2=0;
		}
		else{
		    $c2=($window2/$window)*$overlapLength;
		    if($c2>$overlap){
			$c2=$overlap;
		    }
		    $c1=$overlap-$c2;
		}
	    }
	    else{
		if(($length1==0) && ($length2==0)){ #this case should never happen; otherwise, it would be contained genes case
		    $c1=0;
		    $c2=0;
		}
		else{
		    if($length1==0){
			$ratio1=0;
		    }
		    else{
			$ratio1=$window1/$length1;
		    }
		    if($length2==0){
			$ratio2=0;
		    }
		    else{
			$ratio2=$window2/$length2;
		    }
		    if(($ratio1+$ratio2)==0){
			$c1=0;
			$c2=0;
		    }
		    else{
			$c1=$overlap*$ratio1/($ratio1+$ratio2);
			$c2=$overlap*$ratio2/($ratio1+$ratio2);
		    }
		}
	    }

	    $sum1=$overlapPrevious+$nonOverlap+$c1;
	    $cov1=$sum1/$arr1[2];  #$arr1[2] is length of gene
	    $rounded_cov1=sprintf("%.1f",$cov1);
	    $number_reads1=($cov1*$arr1[2])/$read_length;
	    $rounded_num_reads1=sprintf("%.0f",$number_reads1);
	    if($rounded_cov1>$min_cov){
		$rpkm1=($rounded_num_reads1*1000000000)/($arr1[2]*$total_reads);
		$rounded_rpkm1=sprintf("%.0f",$rpkm1);
	    }
	    else{
		$rounded_rpkm1=0;
	    }
	    printf OUT "%-20s %15d %15d %15s %15s %15s\n",$arr1[6],$arr1[0],$arr1[1],$rounded_cov1,$rounded_num_reads1,$rounded_rpkm1;

	    #set up variables that carry over to the next gene:
	    $overlapPrevious=$c2;
	    $record1=$record2;
	    @arr1=split(" ",$record1);
	} #end of "overlapping genes"
    }
    close(COORDS);
#process the last gene
    $nonOverlap=0;
    for($i=$arr1[7];$i<$arr1[1];$i++){
	$nonOverlap+=$hash{$i};
    }
    $sum1=$overlapPrevious+$utrPrevious+$nonOverlap;
    $cov1=$sum1/$arr1[2];
    $rounded_cov1=sprintf("%.1f",$cov1);
    $number_reads1=($cov1*$arr1[2])/$read_length;
    $rounded_num_reads1=sprintf("%.0f",$number_reads1);
    if($rounded_cov1>$min_cov){
	$rpkm1=($rounded_num_reads1*1000000000)/($arr1[2]*$total_reads);
	$rounded_rpkm1=sprintf("%.0f",$rpkm1);
    }
    else{
	$rounded_rpkm1=0;
    }
    printf OUT "%-20s %15d %15d %15s %15s %15s\n",$arr1[6],$arr1[0],$arr1[1],$rounded_cov1,$rounded_num_reads1,$rounded_rpkm1;
    close(OUT);
}

sub printHelp{
    print "USAGE:\n";
    print "------\n";
    print "[OMP_NUM_THREADS=n] PATH/edge.perl <-g genome> <-p ptt> <-r rnt> <-u reads> [options]\n\n";
    print "MANDATORY FILES:\n";
    print "----------------\n";
    print "-g genome: fasta file containing bacterial genome. If multiple chromosomes/plasmids exist, they must be combined into one file before running EDGE (see MANUAL)\n";
    print "-p ptt: ptt file with coordinates of coding genes, in Genbank format. If multiple chromosomes/plasmids exist, they must be combined into one file (see MANUAL).\n";
    print "-r rnt: rnt file with coordinates of rRNAs and tRNAs, in Genbank format. If multiple chromosomes/plasmids exist, they must be combined into one file (see MANUAL).\n";
    print "-u reads: fastq file of reads. If multiple fastq files exists, see MANUAL to combine them, if possible.\n";
    print "\n";
    print "OPTIONAL FILES/PARAMETERS:\n";
    print "--------------------------\n";
    print "-v reads2: fastq file of mates in paired-end data. If this file is not entered, single-end reads are assumed.\n";
    print "-m min: min is an integer value. It is minimum insert size in paired-end library. Default: 0.\n";
    print "-M max: max is an integer value. It is maximum insert size in paired-end library. Default: 500.\n";
    print "-t threads: threads is an integer value. It is the number of threads to be used by Bowtie2. Default: 1.\n";
    print "OMP_NUM_THREADS is an integer environmental optional parameter that specifies the number of threads to be used to count per base coverage. Note that it is entered before the command ./edge.perl. Default: 16.\n";
    print "-s source_dir: It is a string specifying the absolute of relative path to the directory that contains all scripts. Default: working directory.\n";
    print "-o prefix: It is a string specifying the prefix of all output files. Default: out.\n";
    print "-w window: It is an integer specifying the window size close to overlapping region used to approximate the coverage of a gene close to the overlapping region in order to distrbute the coverage of the overlapping region between two overlapping genes. Default: 100.\n";
    print "-i untranslated region: It is an integer specifying the window size of the untranslated region bewteen the initial transcription site and the start codon. Default: 40.\n";
    print "-x similarity: It is a decimal number spcifying the percentage used to determine when two coverage values are considered similar. For example, if the similarity is x, and coverage of a region is C, then another region is considered similarly expressed if its coverage is in the interval [(1-x)*C,(1+x)*C]. Default: 0.15.\n";
    print "-l read length: It is an integer specifying the read length. If read length is not specofied, the first 1000 reads are used to approximate the read length.\n";
    print "-c minimum coverage: It is an integer specifying the minimum average coverage of gene for gene to be considered expressed. Coverage lower than specified is assumed to be noise and gene is considered to not be expressed. Default: 3.\n";
    print "-n count type: It is 0 or 1 specifying how to count reads that map to multiple places. 0 denotes giving a partial count to each place where the read maps. 1 denotes picking randomly one of the places where the read maps and assigning full count to that one place. Default: 0.\n";
    print "-h: display this help\n";
}
