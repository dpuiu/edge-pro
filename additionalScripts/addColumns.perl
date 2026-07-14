#!/usr/bin/perl -w
# Add columns of two files.
die <<ENDARGS
Usage:
    $0  <file1> <file2> <column of first file> <column of second file> <prefix> <order number>
ENDARGS
    unless $#ARGV == 5;

$file1 = $ARGV[0];
$file2 = $ARGV[1];
$col1 = $ARGV[2];
$col2 = $ARGV[3];
$prefix = $ARGV[4];
$order = $ARGV[5];

$outFile=$prefix.".counts_".$order;
open(OUT,">$outFile")
    || die "can't open file for writing\n";
open(FILE1,"$file1")
    || die "can't open $file1\n";
open(FILE2,"$file2")
    || die "can't open $file2\n";
while(<FILE1>){
    @arr1=split(" ",$_);
    if(eof(FILE2)){
	print OUT "$arr1[0]     $arr1[$col1-1]\n";
    }
    else{
	$record=<FILE2>;
	@arr2=split(" ",$record);
	$sum=$arr1[$col1-1]+$arr2[$col2-1];
	print OUT "$arr1[0]     $sum\n";
    }
}
close(FILE1);
while(<FILE2>){
    @arr2=split(" ",$_);
    print OUT "$arr2[0]     $arr2[$col2-1]\n";
}
close(FILE2);
close(OUT);
