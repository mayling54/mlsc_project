#### links
- [proposal doc](https://docs.google.com/document/d/1NmesBNk9F3Hgv8SmcHdvA5CXzToWlvdAKJ2Udc4reYQ/edit?tab=t.0)
- [google slides](https://docs.google.com/presentation/d/1gNgmo0o9eTAjHwLIz8nSm3Pp-BgwXBgcNjZkT5TX7ew/edit?slide=id.p#slide=id.p)
- [nsclc_manuscript_2023 repo](https://github.com/korsunskylab/nsclc_manuscript_2023)
- [NSCLC data from Broad Institute Single Cell Portal](https://singlecell.broadinstitute.org/single_cell/study/SCP2510/human-lung-cancer-harbors-spatially-organized-stem-immunity-hubs-that-associate-with-response-to-immunotherapy#study-download)

#### raw counts
- counts/barcodes.tsv.gz (2.93mb): single cell barcodes
- counts/counts.mtx.gz (133mb): cell x gene expression matrix
- counts/features.tsv.gz (1.32kb): genes

#### processed data (log-normalized and qc filtered)
- data/barcodes.tsv.gz (2.93mb): single cell barcodes
- data/data.mtx.gz (151mb): cell x gene expression matrix
- data/features.tsv.gz (1.32kb): genes

#### metadata
- metadata.txt.gz (12mb): cell annotations

#### spatial coordinates denoted by patient number (i.e. Pt38 is Patient 38) 
- spatial_Pt38.txt.gz (6.47mb)
- spatial_Pt43.txt.gz (1.31mb)
- spatial_Pt67.txt.gz (5.42mb)
- spatial_Pt73.txt.gz (2.23mb)