#This is the qiime2 scripts used for this project:

`#load some modules
sinteractive -A microbiome -n60 -t 15:00:00
module load bioinfo
module load sra-toolkit
module list
module load Qiime/2-2023.9

############Part One

#demux.qza
qiime tools import \
--type 'SampleData[PairedEndSequencesWithQuality]' \
--input-path manifest.txt \
--input-format PairedEndFastqManifestPhred33V2 \
--output-path demux.qza


#demux.qzv
qiime demux summarize --i-data demux.qza --o-visualization demux.qzv

#DADA2 denoise

echo "Start time"
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux.qza \
  --p-trim-left-f 0 \
  --p-trim-left-r 0 \
  --p-trunc-len-f 200 \
  --p-trunc-len-r 200 \
  --o-table table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza


#Convert .qza to .qzv format

echo "denoising-stats.qzv"
qiime metadata tabulate \
  --m-input-file denoising-stats.qza \
  --o-visualization denoising-stats.qzv

echo "table.qzv"
qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file metadata.txt

echo "rep-seqs.qzv"
qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs.qzv


#echo "Create a phylogenetic tree. (Phylogenetic method)"
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences rep-seqs.qza \
  --o-alignment aligned-rep-seqs.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza


#echo "Rarefaction"
qiime diversity alpha-rarefaction \
  --i-table table.qza \
  --i-phylogeny rooted-tree.qza \
  --p-max-depth 6400 \
  --m-metadata-file metadata.txt \
  --o-visualization alpha-rarefaction.qzv

###Part two

#Create taxonomy

echo "Classify and get .qzv"
qiime feature-classifier classify-sklearn \
  --i-classifier gg-13-8-99-515-806-nb-classifier.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza

echo "Create taxonomy.qzv"
qiime metadata tabulate \
 --m-input-file taxonomy.qza \
 --o-visualization taxonomy.qzv


#####Part three

echo "Diversity analysis"

#Create core-metrics

qiime diversity core-metrics-phylogenetic \
  --i-phylogeny rooted-tree.qza \
  --i-table table.qza \
  --p-sampling-depth 6400 \
  --m-metadata-file metadata.txt \
  --output-dir core-metrics-results

#Chao1
qiime diversity alpha --i-table table.qza --p-metric chao1 --o-alpha-diversity chao1.qza



echo "Statistical testing"
#Statistical testing

echo "visualization statistical testing"
echo "faith-pd"
#faith-pd
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/faith_pd_vector.qza \
  --m-metadata-file metadata.txt \
  --o-visualization core-metrics-results/faith-pd-group-significance.qzv

echo "visualization shannon"
#shannon
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/shannon_vector.qza \
  --m-metadata-file metadata.txt \
  --o-visualization core-metrics-results/shannon-group-significance.qzv

echo "visualization chao1"
#chao1
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/chao1_vector.qza \
  --m-metadata-file metadata.txt \
  --o-visualization core-metrics-results/chao1-group-significance.qzv

echo "visualization Eveness"
#chao1
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/evenness_vector.qza \
  --m-metadata-file metadata.txt \
  --o-visualization core-metrics-results/evenness-group-significance.qzv



echo "visualization and permanova braycurtis"
#braycurtis

#PERMANOVA. This section must be editted on the 4th line: --m-metadata-column, replace body-site with your desired metadata column
qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/braycurtis_distance_matrix.qza \
  --m-metadata-file metadata.txt \
  --m-metadata-column Host \
  --o-visualization core-metrics-results/host-significance.qzv \
  --p-pairwise

echo "visualization and perdisp braycurtis"
#PERMDISP. This section must be editted on the 4th line: --m-metadata-column, replace body-site with your desired metadata column
qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/braycurtis_distance_matrix.qza \
  --m-metadata-file metadata.txt \
  --m-metadata-column Host \
  --p-method 'permdisp' \
  --o-visualization core-metrics-results/braycurtis-host-permdisp.qzv \
  --p-pairwise

echo "visualization and permanova unweigh unifrac"
#Unweigh unifrac

#PERMANOVA. This section must be editted on the 4th line: --m-metadata-column, replace body-site with your desired metadata column
qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/weighted_unifrac_distance_matrix.qza \
  --m-metadata-file metadata.txt \
  --m-metadata-column Harvest \
  --o-visualization core-metrics-results/weighted-unifrac-harvest-significance.qzv \
  --p-pairwise

echo "visualization and permdisp unweigh unifrac"
#PERMDISP. This section must be editted on the 4th line: --m-metadata-column, replace body-site with your desired metadata column
qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/weighted_unifrac_distance_matrix.qza \
  --m-metadata-file metadata.txt \
  --m-metadata-column Harvest \
  --p-method 'permdisp' \
  --o-visualization core-metrics-results/weighted-unifrac-harvest-permdisp.qzv \
  --p-pairwise


#Create custom classifier

#first change directories to a location where you want to save your qiime2 classifier object
cd /depot/bell/<user-name>/qiime
mkdir classifier
cd classifier
wget https://data.qiime2.org/2023.9/common/silva-138-99-seqs.qza
wget https://data.qiime2.org/2023.9/common/silva-138-99-tax.qza


qiime feature-classifier extract-reads \
--i-sequences silva-138-99-seqs.qza \
--p-f-primer AACMGGATTAGATACCCKG  \
--p-r-primer ACGTCATCCCCACCTTCC  \
--p-min-length 50  \
--p-max-length 350 \
--p-n-jobs 12 \
--o-reads ref-seqs-v5v7.qza 


qiime feature-classifier fit-classifier-naive-bayes \
--i-reference-reads ref-seqs-v5v7.qza \
--i-reference-taxonomy silva-138-99-tax.qza \
--o-classifier silva-classifier-v5v7.qza

#Test classifier with my data set

qiime feature-classifier classify-sklearn \
  --i-classifier silva-classifier-v5v7.qza \   ##Classifier you created in the previous step
  --i-reads path/to/rep-seqs.qza \   ##Sequences from your project
  --p-n-jobs -1 \
  --o-classification taxonomy.qza   ##Sequences taxonomy assignment for your project


#Create taxonomy.qzv

qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv  ##Convert to .qzv

#Create taxa-bar-plots.qzv

qiime taxa barplot \
  --i-table comp-table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.txt \
  --o-visualization comp-taxa-bar-plots.qzv

####################################

####################
#Command to filter samples with empty values in Host

qiime feature-table filter-samples \
  --i-table table.qza \
  --m-metadata-file metadata.txt \
  --p-where "CAST([Host] AS BOOL) = FALSE" \
  --o-filtered-table host-filtered-table.qza

#######Order analysis
#Create collapsed taxonomy order
qiime taxa collapse \
 --i-table host-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 4 \
 --o-collapsed-table host-table-order.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table host-table-order.qza \
 --o-composition-table host-pseudo-table-order.qza 

#Create compositional for host analysis host-table.qza

qiime composition add-pseudocount \
  --i-table host-filtered-table.qza \
  --o-composition-table comp-table-host.qza

#Run ANCOM

qiime composition ancom \
  --i-table host-pseudo-table-order.qza \
  --m-metadata-file metadata-host.txt \
  --m-metadata-column Host \
  --o-visualization ancom-host.qzv



#######Family analysis
#Create collapsed taxonomy family
qiime taxa collapse \
 --i-table host-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 5 \
 --o-collapsed-table host-table-family.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table host-table-genus.qza \
 --o-composition-table host-pseudo-table-family.qza 

#Run ANCOM

qiime composition ancom \
  --i-table host-pseudo-table-family.qza \
  --m-metadata-file metadata-host.txt \
  --m-metadata-column Host \
  --o-visualization ancom-host-family.qzv


#######Genus analysis
#Create collapsed taxonomy genus
qiime taxa collapse \
 --i-table host-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 6 \
 --o-collapsed-table host-table-genus.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table host-table-genus.qza \
 --o-composition-table host-pseudo-table-genus.qza 

#Run ANCOM

qiime composition ancom \
  --i-table host-pseudo-table-genus.qza \
  --m-metadata-file metadata-host.txt \
  --m-metadata-column Host \
  --o-visualization ancom-host-genus.qzv



#############

########Neighbor order

qiime feature-table filter-samples \
  --i-table table.qza \
  --m-metadata-file metadata.txt \
  --p-where "CAST([Neighbor] AS BOOL) = FALSE" \
  --o-filtered-table neighbor-filtered-table.qza

#Create collapsed taxonomy 
qiime taxa collapse \
 --i-table neighbor-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 4 \
 --o-collapsed-table neighbor-table-order.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table neighbor-table-order.qza \
 --o-composition-table neighbor-pseudo-table-order.qza

#Run ANCOM neighbor

qiime composition ancom \
  --i-table neighbor-pseudo-table-order.qza \
  --m-metadata-file metadata-neighbor.txt \
  --m-metadata-column Neighbor \
  --o-visualization ancom-neighbor.qzv


########Neighbor family

#Create collapsed taxonomy 
qiime taxa collapse \
 --i-table neighbor-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 5 \
 --o-collapsed-table neighbor-table-genus.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table neighbor-table-genus.qza \
 --o-composition-table neighbor-pseudo-table-genus.qza

#Run ANCOM neighbor

qiime composition ancom \
  --i-table neighbor-pseudo-table-genus.qza \
  --m-metadata-file metadata-neighbor.txt \
  --m-metadata-column Neighbor \
  --o-visualization ancom-neighbor-genus.qzv

########Neighbor genus

#Create collapsed taxonomy 
qiime taxa collapse \
 --i-table neighbor-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 6 \
 --o-collapsed-table neighbor-table-genus.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table neighbor-table-genus.qza \
 --o-composition-table neighbor-pseudo-table-genus.qza

#Run ANCOM neighbor

qiime composition ancom \
  --i-table neighbor-pseudo-table-genus.qza \
  --m-metadata-file metadata-neighbor.txt \
  --m-metadata-column Neighbor \
  --o-visualization ancom-neighbor-genus.qzv

#############

########Harvest

qiime feature-table filter-samples \
  --i-table table.qza \
  --m-metadata-file metadata.txt \
  --p-where "CAST([Harvest] AS BOOL) = FALSE" \
  --o-filtered-table harvest-filtered-table.qza

#Create collapsed taxonomy
qiime taxa collapse \
 --i-table harvest-filtered-table.qza \
 --i-taxonomy taxonomy.qza \
 --p-level 5 \
 --o-collapsed-table harvest-table-genus.qza

#add pseudocount
qiime composition add-pseudocount \
 --i-table harvest-table-genus.qza \
 --o-composition-table harvest-pseudo-table-genus.qza

#Run ANCOM harvest

qiime composition ancom \
  --i-table harvest-pseudo-table-genus.qza \
  --m-metadata-file metadata-harvest.txt \
  --m-metadata-column Harvest \
  --o-visualization ancom-harvest.qzv



echo "End time"
date +"%d %B %Y %H:%M:%S"`
