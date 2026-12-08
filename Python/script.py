#!/usr/bin/env python
# coding: utf-8

# In[1]:


#import libraries for data analysis and visualization
import numpy as np
import pandas as pd
import matplotlib.pyplot as mplt
import seaborn as sbn
import argparse
from pathlib import Path


# In[3]:


#generalisation for unseen data

#create parser for user to enter input files
parser = argparse.ArgumentParser(description="deseq2 gene expression")

#allows user to enter tsv files and uses a default file if no other is provided
parser.add_argument("--input_1", type=str, default="A_vs_D.deseq2.results.tsv",
                    help="Path to the first deseq2 tsv file")
parser.add_argument("--input_2",type=str, default="A_vs_C.deseq2.results.tsv",
                    help="Path to the second deseq2 tsv file")

#user cna change name of the comparisons
parser.add_argument("--comparison_1", type=str, default="A vs D", help="First comparison name")
parser.add_argument("--comparison_2", type=str, default="A vs C", help="Second comparison name")

#read arguments enterted by user
args = parser.parse_args()


# In[4]:


#changed names of all the defined variables to genralize the code
#define input data as path objs
INPUT_1 = Path(args.input_1)
INPUT_2 = Path(args.input_2)

#defining comparison names
COMPARISON_1 = args.comparison_1
COMPARISON_2 = args.comparison_2

#define significant and log2foldchange
padj_th = 0.05
logfc_th = 1

#read and prep input data and check if exists
def load_data(filename):
    if not filename.is_file():
        raise FileNotFoundError(f"Input file not found: {filename}")
    deseq = pd.read_csv(filename, sep="\t")

    #convert columns to num values and repalce invalid entries with NaN
    numeric_columns = ["baseMean", "log2FoldChange", "pvalue", "padj"]
    for col in numeric_columns:
        deseq[col] = pd.to_numeric(deseq[col], errors = "coerce")
    #replace pvalues that are invalid (not between 0 and 1) with nan
    for col in ["pvalue", "padj"]:
        deseq.loc[~deseq[col].between(0, 1), col] = np.nan
    return deseq

deseq_1 = load_data(INPUT_1)
deseq_2 = load_data(INPUT_2)


# In[5]:


#fucntion to identify significant genes and display missing values
def analyse(deseq, name):
    print(name)
    print(deseq.isnull().sum())

    #filter genes based on padj
    sig_val = deseq[deseq["padj"] <= padj_th]

    #identify upregulated and downregulated genes using log2fc
    upregulated = sig_val[sig_val["log2FoldChange"] >= logfc_th].copy()
    downregulated = sig_val[sig_val["log2FoldChange"] <= -logfc_th].copy()

    #display no. of each type
    print("Upregulated genes:", len(upregulated))
    print("Downregulated genes:", len(downregulated))

    #label genes
    upregulated["regulation"] = "Upregulated"
    downregulated["regulation"] = "Downregulated"

    #combine in one df
    sig_genes = pd.concat([upregulated, downregulated], ignore_index=True)

    sig_genes["comparison"] = name

    sig_genes = sig_genes[["gene_id", "comparison", "log2FoldChange", "pvalue", "padj", "regulation"]]
    print(sig_genes.head())

    #create df contatining number of sig genes
    gene_counts = pd.DataFrame({"comparison": [name], "upregulated": [len(upregulated)], "downregulated": [len(downregulated)], 
                                "total": [len(sig_genes)]})
    #summary stats
    summary = deseq[["pvalue", "padj", "log2FoldChange"]].describe()

    return sig_genes, gene_counts, summary



# In[6]:


#run analysis for both datasets
genes_1, counts_1, summary_1 = analyse(deseq_1, COMPARISON_1)
genes_2, counts_2, summary_2 = analyse(deseq_2, COMPARISON_2)

#combine all sig genes in to one df
all_sig_genes = pd.concat([genes_1, genes_2], ignore_index=True)

#export to a csv
all_sig_genes.to_csv("significant_genes.csv", index=False)


# In[7]:


#combining gene counts
all_counts = pd.concat([counts_1, counts_2], ignore_index=True)


# In[8]:


#exporting counts and summanry stats into a txt file
with open("summary_stats.txt", "w") as file:
    file.write("\n\nGene counts\n\n")
    file.write(all_counts.to_string(index=False))

    file.write("\n\n" + COMPARISON_1 + "\n\n")
    file.write(summary_1.to_string())

    file.write("\n\n" + COMPARISON_2 + "\n\n")
    file.write(summary_2.to_string())


# In[9]:


###volcano plot

#function to generate volcano plots for each comparison when called
def volcano(deseq, sig_genes, name):
    volcanoplt = deseq.copy()
    volcanoplt = volcanoplt.dropna(
    subset=["log2FoldChange", "padj"])

    #setting a minimum padj value to account for unseen data
    volcanoplt["-log10padj"] = -np.log10(volcanoplt["padj"].clip(lower=1e-300))

    #associate gene ids with their regulation
    gene_regulation = sig_genes.set_index("gene_id")["regulation"]

    #map regulation to each gene and title any remaining points as not significant
    volcanoplt["significance"] = volcanoplt["gene_id"].map(gene_regulation)
    volcanoplt["significance"] = volcanoplt["significance"].fillna("Not Significant")

    #generate plot, aesthetics, titles
    mplt.figure()
    plot = sbn.scatterplot(data=volcanoplt, x="log2FoldChange", y="-log10padj", hue="significance",
    palette={"Upregulated": "firebrick","Downregulated": "skyblue","Not Significant": "grey"}, 
    s=50, alpha=0.6)

    plot.set_title("Volcano Plot: " + name)

    mplt.tight_layout()
    mplt.savefig(name + "_volcano.png", dpi=300)
    mplt.show()


# In[10]:


volcano(deseq_1, genes_1, COMPARISON_1)
volcano(deseq_2, genes_2, COMPARISON_2)


# In[11]:


##MA PLOT
#function to generate a plot for each comparison
def ma_plot(deseq, sig_genes, name):

    maplot = deseq.copy()

    #remove rows with missing values and remove zero and negative base mean values
    maplot = maplot.dropna(subset=["baseMean", "log2FoldChange", "padj"])
    maplot = maplot[maplot["baseMean"] > 0].copy()

    #associate gene ids with their regulation
    gene_regulation = sig_genes.set_index("gene_id")["regulation"]

    maplot["significance"] = maplot["gene_id"].map(gene_regulation)

    maplot["significance"] = maplot["significance"].fillna("Not Significant")

    #create a plot and colour genes based on significance
    mplt.figure()
    plot = sbn.scatterplot(data=maplot, x="baseMean", y="log2FoldChange", hue="significance",
    palette={"Upregulated": "firebrick","Downregulated": "skyblue","Not Significant": "grey"}, 
    s=50, alpha=0.6)

    #setting x axis and plot titles
    plot.set_xscale("log")
    plot.set_title("MA Plot: " + name)

    mplt.tight_layout()
    mplt.savefig(name + "_MA.png", dpi=300)
    mplt.show()


# In[12]:


ma_plot(deseq_1, genes_1, COMPARISON_1)
ma_plot(deseq_2, genes_2, COMPARISON_2)


# In[13]:


##Histogram

#function to generate histogram, and adjusting its aesthetics
def histogram(deseq, name):

    mplt.figure()

    plot = sbn.histplot(data=deseq, x="pvalue", bins=20, color="steelblue")

    plot.set_title("P-value Distribution: " + name)

    mplt.tight_layout()
    mplt.savefig(name + "_histogram.png", dpi=300)
    mplt.show()


# In[14]:


histogram(deseq_1, COMPARISON_1)
histogram(deseq_2, COMPARISON_2)


# In[15]:


##HEATMAP
#fucntion for heatmap, slelecting top 25 sig genes
def heatmapplt(sig_genes, name):
    topgenes = sig_genes.sort_values("padj").head(25)

    #prevent plotting errors for unseen datasets
    if topgenes.empty:
        print("No significant genes found for " + name)
        return

    #plot heatmap and set aesthetics
    heatmap = topgenes.set_index("gene_id")[["log2FoldChange"]]

    mplt.figure(figsize=(5, 10))

    plot = sbn.heatmap(data=heatmap, cmap="RdBu_r", center=0, annot=True, fmt=".2f", 
                   linewidths=0.5, yticklabels=True, cbar_kws={"label": "Log2 Fold Change"})

    plot.set_title("Heatmap: " + name)

    mplt.tight_layout()
    mplt.savefig(name+ "_heatmap.png", dpi=300)
    mplt.show()


# In[16]:


heatmapplt(genes_1, COMPARISON_1)
heatmapplt(genes_2, COMPARISON_2)


# In[19]:


all_sig_genes.head(20)

