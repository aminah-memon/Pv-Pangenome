# Mapping and Benchmarking of PvPan pangenome graph

This section of analysis is split up into two section that can be done in tandem: A) Mapping of global isolates to PvPan and linear mapping, and B) Validating PvPan using leave-one-out (LOO) benchmarking.

## Mapping of global isolates to PvPan

Mapping is done twice: A) Linear mapping to PvP01, and B) Mapping to PvPan. The results can be compared to assess how PvPan compares to traditional linear mapping. 

Mapping to PvPan can be done the known way/most common way with vg giraffe, or by mapping to the personal pangenome (new way and unpublished, foudn in https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/sa_refgraph_hackathon_2023.md).

### Pre-requirements and steps: obtaining the global isolates

Download fastqs (MalariaGEN Pv4 dataset), trim and remove host DNA. Filter by Fws. 

scripts:  
/Scripts/data_processing.sh  
/Scripts/PvPan_mapping_personalised.py (includes /Scripts/Pvivax_Pangenome/Scripts/PvPan_surject.sh & /Scripts/PvPan_bam_qc.sh)

