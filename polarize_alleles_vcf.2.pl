#!/usr/bin/perl

use warnings;
use strict;
use Getopt::Long;

#Max Lundberg 2023

#This is script to polarize alleles in a vcf file based on outgroup
#species information. 

my ($ref_species_vcf,$outgroup_info,$help);

GetOptions ("ref_species_vcf=s"	 =>\$ref_species_vcf,
	    "outgroup_info=s"	 =>\$outgroup_info,
	    "help"	         =>\$help	
	    );


my $USAGE = <<"USAGE";

Usage: polarize_alleles_vcf.2.pl --ref_species_vcf <FILE.vcf> --outgroup_info <FILE> 
--ref_species_vcf	vcf file with data from the reference species
--outgroup_info		file containing data from outgroup. This should be in the format: 
			sequence, position and allele in the outgroup species (REF/specific allele).
--help			display this message

USAGE

if(!$ref_species_vcf){die "\nMust specify a reference vcf file!\n$USAGE\n"}
if(!$outgroup_info){die "\nMust specify an outgroup info file!\n$USAGE\n"}


###################################

#Open outgroup info file 

my %ancestral_allele;

open(OUTINFO,$outgroup_info) or die "cannot open outgroup info file $outgroup_info\n";

while(my $outgroup_info=<OUTINFO>){

	chomp($outgroup_info);
	
	my @outgroup_info=split("\t",$outgroup_info);
	my $out_interval=join(":",@outgroup_info[0..1]);
	
	$ancestral_allele{$out_interval}=$outgroup_info[2];

	}

###################################



$,="\t";


###################################

#Open reference vcf file 



if($ref_species_vcf=~/gz$/){
	open(VCF_REF,"zcat $ref_species_vcf |") or die "cannot open vcf ref file $ref_species_vcf !\n";	
	}
else{
	open(VCF_REF,$ref_species_vcf) or die "cannot open vcf ref file $ref_species_vcf ! \n";
	}


#Also write to a file where we can list all the changes that have occured 
open(CHANGE_INFO,">${ref_species_vcf}.changes.out");


while(my $input=<VCF_REF>){

	if($input=~/^#/){
		print $input
		}
	else{

		chomp($input);	
			
		my @input=split("\t",$input); 

		my ($scaffold,$pos)=@input[0..1];

		my $interval=join(":",$scaffold,$pos);

		my ($ref,$alt)=@input[3..4];


		if(exists($ancestral_allele{$interval})){

			if($ancestral_allele{$interval} eq "REF"){

				print "$input\n";

				}
			else{
			
				#We have to check if the same alternate allele exists in the outgroup

				if($ancestral_allele{$interval} eq $alt){

	
					#Print the same information about the locus as before, with the exception of swapping ALT and REF	
					print $input[0],$input[1],$input[2],$alt,$ref,$input[5],$input[6],$input[7],$input[8];


					#Go through each genotypes and change them

					for(@input[9..$#input]){

						my @gene_info=split(":",$_);

						my $geno=$gene_info[0]; 

						$geno=~tr/01/10/;

						my $new_gene_info=join(":",$geno,@gene_info[1..$#gene_info]); 
						
						print "\t$new_gene_info";
					
						}
				
					print "\n";
		
					print CHANGE_INFO "$scaffold\t$pos\tflipped\n"
					}

				else{
					print CHANGE_INFO "$scaffold\t$pos\talternate_not_matching\n";
					
					}

				} 
			}



		}
	}










