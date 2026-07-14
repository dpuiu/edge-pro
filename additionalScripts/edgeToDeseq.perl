#!/usr/bin/perl -w
#Combine EDGE output files into format that DESeq takes.
die <<ENDARGS
Usage:
    $0 <file1> <file2> <...>  
ENDARGS
    unless $#ARGV > 0;

$num_files=$#ARGV+1;
for($i=0;$i<$num_files;$i++){
    $file[$i] = $ARGV[$i];
}

open(FILE,"$file[0]")
    || die "can't open $file[0]";
open(DESEQ,">deseqFile")
    || die "can't open deseqFile\n";
<FILE>;
<FILE>;
print DESEQ "gene\t$file[0]\n";
while(<FILE>){
    @arr=split(" ",$_);
    print DESEQ "$arr[0]\t$arr[4]\n";
}
close(FILE);
close(DESEQ);

for($i=1;$i<$num_files;$i++){
    open(TEMP,">temp")
	|| die "can't open temp file for writing\n";
    open(DESEQ,"deseqFile")
	|| die "can't open $deseqFile\n";
    open(FILE2,"$file[$i]") 
	|| die "can't open $file[$i]\n";
    <FILE2>;
    <FILE2>;
    $record=<DESEQ>;
    chomp($record);
    print TEMP "$record\t$file[$i]\n";
    while(<DESEQ>){
	chomp;
	print TEMP "$_\t";
	$record=<FILE2>;
	@arr=split(" ",$record);
	print TEMP "$arr[4]\n";
    }
    close(FILE2);
    close(DESEQ);
    close(TEMP);
    system("mv temp deseqFile");
}
