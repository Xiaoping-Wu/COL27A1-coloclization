#!/bin/bash
fam=$(realpath $1)
phe=$(realpath $2)
vcf=$(realpath $3)
out_geno=$(realpath $4)

# Create a temporary folder
timestamp=$(date +%Y%m%d_%H%M%S)
jobid=$$
folder_name="job_${jobid}_${timestamp}"
mkdir -p "tmp/$folder_name"
#echo "Created folder: tmp/$folder_name"

join -1 2 -2 1 <(sort -k2,2 $fam) <(awk '{print $2,$3}' ${phe} |sort -k1,1 ) |awk '{print $1}' >tmp/$folder_name/keepid.txt
head tmp/$folder_name/keepid.txt

plink2 --vcf $vcf \
  --snps rs72760655,rs1469598 \
  --make-pgen   \
  --out tmp/$folder_name/geno
  

plink2 --pfile tmp/$folder_name/geno \
  --keep tmp/$folder_name/keepid.txt \
  --export vcf-4.2 bgz \
  --double-id \
  --out $out_geno
  
zgrep -v "^##" $out_geno.vcf.gz|awk 'NR==1'|tr '\t' '\n' >tmp/$folder_name/tmp1
zgrep -v "^##" $out_geno.vcf.gz|awk 'NR==2'|tr '\t' '\n' >tmp/$folder_name/tmp2
zgrep -v "^##" $out_geno.vcf.gz|awk 'NR==3'|tr '\t' '\n' >tmp/$folder_name/tmp3

paste tmp/$folder_name/tmp1 tmp/$folder_name/tmp2 >tmp/$folder_name/merge1
paste tmp/$folder_name/merge1  tmp/$folder_name/tmp3 >${out_geno}.tsv


## check allele frequency
plink2 --pfile tmp/$folder_name/geno \
  --keep tmp/$folder_name/keepid.txt \
  --freq 
  --out $out_geno
#rm -r tmp/$folder_name/