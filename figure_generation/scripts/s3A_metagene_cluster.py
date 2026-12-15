import subprocess
import os

matrix = "../data/3runs_2_merge.gz"
beds = "../data/3runs_2_merge.bed"
bws = ["../data/" + name + ".bw" for name in ["SRX027332", "SRX000540", "SRX000583", "SRX022695", "SRX143842"]]

if not os.path.isfile(matrix):
    subprocess.run(["computeMatrix", "reference-point", "--referencePoint", "center", "-p", "8", "-S"] + bws +
                   ["-R", beds, "-a", "1500", "-b", "1500", "--binSize", "50", "--missingDataAsZero", "-o", matrix], check=True)

subprocess.run(["plotHeatmap", "--kmeans", "3", "-m", matrix, "-out", "../figures/S3A_metagene_cluster.svg",
                "--outFileSortedRegions", "../data/fire_3runs_BOX.svg3.bed"], check=True)
