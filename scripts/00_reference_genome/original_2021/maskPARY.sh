#!/usr/bin/env bash

# change to refs folder
cd /research/labs/neurology/fryer/projects/references/human

# separate reference genome by chr
# This chunk of code is from https://crashcourse.housegordon.org/split-fasta-files.html
mkdir byChr
cd byChr
csplit -s -z ../GRCh38.primary_assembly.genome.fa '/>/' '{*}'
for i in xx* ; do \
  n=$(sed 's/>// ; s/ .*// ; 1q' "$i") ; \
  mv "$i" "$n.fa" ; \
 done

# get chromosome order
cat ../GRCh38.primary_assembly.genome.fa | grep \> > chromosome_order.txt

# Hard mask PAR1
# PAR1 253,734 - 2,741,125
sed -e '/^>/b;253734,2741125s/[ATCG]/N/g' chrY.fa > chrY_PAR1_masked.fa

# Hard mask PAR2
# PAR2 57,062,156 - 57,212,074
sed -e '/^>/b;57062156,57212074s/[ATCG]/N/g' chrY_PAR1_masked.fa > chrY_PAR1_PAR2_masked.fa

# paste chr back together to make new masked ref genome
cat chr1.fa > YPARs_masked.fa
cat chr2.fa >> YPARs_masked.fa
cat chr3.fa >> YPARs_masked.fa
cat chr4.fa >> YPARs_masked.fa
cat chr5.fa >> YPARs_masked.fa
cat chr6.fa >> YPARs_masked.fa
cat chr7.fa >> YPARs_masked.fa
cat chr8.fa >> YPARs_masked.fa
cat chr9.fa >> YPARs_masked.fa
cat chr10.fa >> YPARs_masked.fa
cat chr11.fa >> YPARs_masked.fa
cat chr12.fa >> YPARs_masked.fa
cat chr13.fa >> YPARs_masked.fa
cat chr14.fa >> YPARs_masked.fa
cat chr15.fa >> YPARs_masked.fa
cat chr16.fa >> YPARs_masked.fa
cat chr17.fa >> YPARs_masked.fa
cat chr18.fa >> YPARs_masked.fa
cat chr19.fa >> YPARs_masked.fa
cat chr20.fa >> YPARs_masked.fa
cat chr21.fa >> YPARs_masked.fa
cat chr22.fa >> YPARs_masked.fa
cat chrX.fa >> YPARs_masked.fa
cat chrY_PAR1_PAR2_masked.fa >> YPARs_masked.fa
cat chrM.fa >> YPARs_masked.fa
cat GL000008.2.fa >> YPARs_masked.fa
cat GL000009.2.fa >> YPARs_masked.fa
cat GL000194.1.fa >> YPARs_masked.fa
cat GL000195.1.fa >> YPARs_masked.fa
cat GL000205.2.fa >> YPARs_masked.fa
cat GL000208.1.fa >> YPARs_masked.fa
cat GL000213.1.fa >> YPARs_masked.fa
cat GL000214.1.fa >> YPARs_masked.fa
cat GL000216.2.fa >> YPARs_masked.fa
cat GL000218.1.fa >> YPARs_masked.fa
cat GL000219.1.fa >> YPARs_masked.fa
cat GL000220.1.fa >> YPARs_masked.fa
cat GL000221.1.fa >> YPARs_masked.fa
cat GL000224.1.fa >> YPARs_masked.fa
cat GL000225.1.fa >> YPARs_masked.fa
cat GL000226.1.fa >> YPARs_masked.fa
cat KI270302.1.fa >> YPARs_masked.fa
cat KI270303.1.fa >> YPARs_masked.fa
cat KI270304.1.fa >> YPARs_masked.fa
cat KI270305.1.fa >> YPARs_masked.fa
cat KI270310.1.fa >> YPARs_masked.fa
cat KI270311.1.fa >> YPARs_masked.fa
cat KI270312.1.fa >> YPARs_masked.fa
cat KI270315.1.fa >> YPARs_masked.fa
cat KI270316.1.fa >> YPARs_masked.fa
cat KI270317.1.fa >> YPARs_masked.fa
cat KI270320.1.fa >> YPARs_masked.fa
cat KI270322.1.fa >> YPARs_masked.fa
cat KI270329.1.fa >> YPARs_masked.fa
cat KI270330.1.fa >> YPARs_masked.fa
cat KI270333.1.fa >> YPARs_masked.fa
cat KI270334.1.fa >> YPARs_masked.fa
cat KI270335.1.fa >> YPARs_masked.fa
cat KI270336.1.fa >> YPARs_masked.fa
cat KI270337.1.fa >> YPARs_masked.fa
cat KI270338.1.fa >> YPARs_masked.fa
cat KI270340.1.fa >> YPARs_masked.fa
cat KI270362.1.fa >> YPARs_masked.fa
cat KI270363.1.fa >> YPARs_masked.fa
cat KI270364.1.fa >> YPARs_masked.fa
cat KI270366.1.fa >> YPARs_masked.fa
cat KI270371.1.fa >> YPARs_masked.fa
cat KI270372.1.fa >> YPARs_masked.fa
cat KI270373.1.fa >> YPARs_masked.fa
cat KI270374.1.fa >> YPARs_masked.fa
cat KI270375.1.fa >> YPARs_masked.fa
cat KI270376.1.fa >> YPARs_masked.fa
cat KI270378.1.fa >> YPARs_masked.fa
cat KI270379.1.fa >> YPARs_masked.fa
cat KI270381.1.fa >> YPARs_masked.fa
cat KI270382.1.fa >> YPARs_masked.fa
cat KI270383.1.fa >> YPARs_masked.fa
cat KI270384.1.fa >> YPARs_masked.fa
cat KI270385.1.fa >> YPARs_masked.fa
cat KI270386.1.fa >> YPARs_masked.fa
cat KI270387.1.fa >> YPARs_masked.fa
cat KI270388.1.fa >> YPARs_masked.fa
cat KI270389.1.fa >> YPARs_masked.fa
cat KI270390.1.fa >> YPARs_masked.fa
cat KI270391.1.fa >> YPARs_masked.fa
cat KI270392.1.fa >> YPARs_masked.fa
cat KI270393.1.fa >> YPARs_masked.fa
cat KI270394.1.fa >> YPARs_masked.fa
cat KI270395.1.fa >> YPARs_masked.fa
cat KI270396.1.fa >> YPARs_masked.fa
cat KI270411.1.fa >> YPARs_masked.fa
cat KI270412.1.fa >> YPARs_masked.fa
cat KI270414.1.fa >> YPARs_masked.fa
cat KI270417.1.fa >> YPARs_masked.fa
cat KI270418.1.fa >> YPARs_masked.fa
cat KI270419.1.fa >> YPARs_masked.fa
cat KI270420.1.fa >> YPARs_masked.fa
cat KI270422.1.fa >> YPARs_masked.fa
cat KI270423.1.fa >> YPARs_masked.fa
cat KI270424.1.fa >> YPARs_masked.fa
cat KI270425.1.fa >> YPARs_masked.fa
cat KI270429.1.fa >> YPARs_masked.fa
cat KI270435.1.fa >> YPARs_masked.fa
cat KI270438.1.fa >> YPARs_masked.fa
cat KI270442.1.fa >> YPARs_masked.fa
cat KI270448.1.fa >> YPARs_masked.fa
cat KI270465.1.fa >> YPARs_masked.fa
cat KI270466.1.fa >> YPARs_masked.fa
cat KI270467.1.fa >> YPARs_masked.fa
cat KI270468.1.fa >> YPARs_masked.fa
cat KI270507.1.fa >> YPARs_masked.fa
cat KI270508.1.fa >> YPARs_masked.fa
cat KI270509.1.fa >> YPARs_masked.fa
cat KI270510.1.fa >> YPARs_masked.fa
cat KI270511.1.fa >> YPARs_masked.fa
cat KI270512.1.fa >> YPARs_masked.fa
cat KI270515.1.fa >> YPARs_masked.fa
cat KI270516.1.fa >> YPARs_masked.fa
cat KI270517.1.fa >> YPARs_masked.fa
cat KI270518.1.fa >> YPARs_masked.fa
cat KI270519.1.fa >> YPARs_masked.fa
cat KI270521.1.fa >> YPARs_masked.fa
cat KI270522.1.fa >> YPARs_masked.fa
cat KI270528.1.fa >> YPARs_masked.fa
cat KI270529.1.fa >> YPARs_masked.fa
cat KI270530.1.fa >> YPARs_masked.fa
cat KI270538.1.fa >> YPARs_masked.fa
cat KI270539.1.fa >> YPARs_masked.fa
cat KI270544.1.fa >> YPARs_masked.fa
cat KI270548.1.fa >> YPARs_masked.fa
cat KI270579.1.fa >> YPARs_masked.fa
cat KI270580.1.fa >> YPARs_masked.fa
cat KI270581.1.fa >> YPARs_masked.fa
cat KI270582.1.fa >> YPARs_masked.fa
cat KI270583.1.fa >> YPARs_masked.fa
cat KI270584.1.fa >> YPARs_masked.fa
cat KI270587.1.fa >> YPARs_masked.fa
cat KI270588.1.fa >> YPARs_masked.fa
cat KI270589.1.fa >> YPARs_masked.fa
cat KI270590.1.fa >> YPARs_masked.fa
cat KI270591.1.fa >> YPARs_masked.fa
cat KI270593.1.fa >> YPARs_masked.fa
cat KI270706.1.fa >> YPARs_masked.fa
cat KI270707.1.fa >> YPARs_masked.fa
cat KI270708.1.fa >> YPARs_masked.fa
cat KI270709.1.fa >> YPARs_masked.fa
cat KI270710.1.fa >> YPARs_masked.fa
cat KI270711.1.fa >> YPARs_masked.fa
cat KI270712.1.fa >> YPARs_masked.fa
cat KI270713.1.fa >> YPARs_masked.fa
cat KI270714.1.fa >> YPARs_masked.fa
cat KI270715.1.fa >> YPARs_masked.fa
cat KI270716.1.fa >> YPARs_masked.fa
cat KI270717.1.fa >> YPARs_masked.fa
cat KI270718.1.fa >> YPARs_masked.fa
cat KI270719.1.fa >> YPARs_masked.fa
cat KI270720.1.fa >> YPARs_masked.fa
cat KI270721.1.fa >> YPARs_masked.fa
cat KI270722.1.fa >> YPARs_masked.fa
cat KI270723.1.fa >> YPARs_masked.fa
cat KI270724.1.fa >> YPARs_masked.fa
cat KI270725.1.fa >> YPARs_masked.fa
cat KI270726.1.fa >> YPARs_masked.fa
cat KI270727.1.fa >> YPARs_masked.fa
cat KI270728.1.fa >> YPARs_masked.fa
cat KI270729.1.fa >> YPARs_masked.fa
cat KI270730.1.fa >> YPARs_masked.fa
cat KI270731.1.fa >> YPARs_masked.fa
cat KI270732.1.fa >> YPARs_masked.fa
cat KI270733.1.fa >> YPARs_masked.fa
cat KI270734.1.fa >> YPARs_masked.fa
cat KI270735.1.fa >> YPARs_masked.fa
cat KI270736.1.fa >> YPARs_masked.fa
cat KI270737.1.fa >> YPARs_masked.fa
cat KI270738.1.fa >> YPARs_masked.fa
cat KI270739.1.fa >> YPARs_masked.fa
cat KI270740.1.fa >> YPARs_masked.fa
cat KI270741.1.fa >> YPARs_masked.fa
cat KI270742.1.fa >> YPARs_masked.fa
cat KI270743.1.fa >> YPARs_masked.fa
cat KI270744.1.fa >> YPARs_masked.fa
cat KI270745.1.fa >> YPARs_masked.fa
cat KI270746.1.fa >> YPARs_masked.fa
cat KI270747.1.fa >> YPARs_masked.fa
cat KI270748.1.fa >> YPARs_masked.fa
cat KI270749.1.fa >> YPARs_masked.fa
cat KI270750.1.fa >> YPARs_masked.fa
cat KI270751.1.fa >> YPARs_masked.fa
cat KI270752.1.fa >> YPARs_masked.fa
cat KI270753.1.fa >> YPARs_masked.fa
cat KI270754.1.fa >> YPARs_masked.fa
cat KI270755.1.fa >> YPARs_masked.fa
cat KI270756.1.fa >> YPARs_masked.fa
cat KI270757.1.fa >> YPARs_masked.fa

# cleanup
mv YPARs_masked.fa ../GRCh38_YPARsmasked_XY.fa
cd ..
rm -rf byChr
