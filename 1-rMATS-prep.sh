SAMPLE=wb-18

module load bioinfo-tools
module load rMATS-turbo

rmats.py --b1 ./libraries/$SAMPLE.txt --gtf ./genome.genes.flybasewithcurated.gtf \
 --readLength 151 --variable-read-length --novelSS --mil 50 --mel 500 -t paired --allow-clipping \
 --nthread 5 --libType fr-firststrand --anchorLength 3 \
 --od ./output-prep-$SAMPLE-mel-500 --tmp ./tmp-$SAMPLE-mel-500 --task prep