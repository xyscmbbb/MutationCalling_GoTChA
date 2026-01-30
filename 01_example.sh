/home/xuyushan/digest/code/01a_Split.sh "/home/xuyushan/digest/data/JS_184_2_gDNA_S2_R1_001.fastq.gz" "/home/xuyushan/digest/JS_184_2_gDNA_S2" 10000000 8


python /home/xuyushan/digest/code/01b_Filter.py \
    --base_dir "/home/xuyushan/digest/JS_184_2_gDNA_S2" \
    --min_quality 15 \
    --max_bad_bases 1 \
    --read R1 \
    --ncores 32

