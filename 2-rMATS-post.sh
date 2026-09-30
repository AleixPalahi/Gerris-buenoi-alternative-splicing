# All the temporary files for each sample were copied into the directory ./prep-tmp-files


rmats.py --b1 ./D.txt --b2 ./W.txt --gtf ./genome.genes.flybasewithcurated.gtf \
 --readLength 150 --variable-read-length --novelSS --mil 50 --mel 2000 -t paired --allow-clipping --nthread 5 \
 --od ./output-post \
 --tmp ./prep-tmp-files \
 --task post