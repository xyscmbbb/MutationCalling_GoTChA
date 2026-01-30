sample="JS_184_2_gDNA_S2"
gene="NPM1"

python /home/xuyushan/digest/code/02_MutationCalling.py \
  -d /home/xuyushan/digest/JS_184_2_gDNA_S2/Filtered \
  -r R2 \
  -p AAGAGACTTCCTCCACTGCCAGA \
  -s ${sample} \
  -o /home/xuyushan/digest/${sample}/Output/${gene}_${sample}_primed_matched_bc_genotyped.tsv \
  -j 32 \
  -m 1 \
  -w /home/xuyushan/digest/737K-cratac-v1.txt \
  --wt AGATC \
  --mut ACAGA