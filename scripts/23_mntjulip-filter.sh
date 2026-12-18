
BASEDIR=/mnt/d/Bioinformatics/transcriptomics-data/
WORKDIR=${BASEDIR}/MntJulip
SWDIR=/home/ianca/software/MntJULiP

## collect diff splicing stats
### DSR:
python3  ${SWDIR}/filter_DSR_introns.py --dir ${WORKDIR}/Ctrl-vs-Test --pvalue 0.05 --qvalue 1.0 --dpsi 0.05

wait

## DSA:
# FC=4.0
# cat ${WORKDIR}/Ctrl-vs-Test/diff_introns.txt | grep -v value | awk '{ if (($8!="NA") && ($8*1.0<=0.05) && (($10 && ($11/($10*1.0)<1/4.0 || $11/($10*1.0)>4.0)) || ($11 && ($10/($11*1.0)<1/4.0 || $10/($11*1.0)>4.0)))) print $_; }'
