# NEXPCP-Nextflow_Peak_Calling_Pipeline

This README is a run guide for lab members who want to submit their own BAM data through the peak calling pipeline with SLURM.

The pipeline is configured around the lab's cluster, containers, file naming, and reference files. Before submitting a job, check every file path in your run script and replace lab-specific paths with paths for your experiment. The SLURM template below is a starting point.

## Before you submit

1. Place each BAM and its BAI index where the cluster can read them.
2. Use a filename that identifies the condition, histone or assay, replicate, and biological replicate in the first four underscore-separated fields. For example:

       H1low_H3K27me3_r1_B1.aligned.bam
       H1low_H3K27me3_r1_B1.aligned.bam.bai

3. Make sure the BAM glob patterns match both the BAM and index files. Every input BAM needs an index.
4. This implementation expects three replicates for IDR. Use consistent labels across the three replicates. Give BAMs and resulting peak files unique filenames, even when they are stored in different directories; Nextflow stages task inputs by filename, and duplicate basenames cause an input file name collision.
5. Put each run in its own launch directory. Nextflow writes published outputs and its work directory relative to the directory where you launch the command.
6. Check that the reference FASTA, FASTA index, gene annotations, and other resources listed in the parameter reference are correct for your organism and assembly.

The pipeline parses the first filename fields as condition, histone/assay, replicate, and biological replicate. Keep the same order in every BAM filename. The active workflow also launches gene-set, ATAC signal, CpG, and roadmap/Pro-seq analyses using the auxiliary inputs below. The main script initializes many of those paths to files from an existing lab run. Add command-line overrides for any lab-specific path that does not exist or does not match your study; otherwise the workflow can fail or analyze unrelated data.

## SLURM run script

Copy this template to a file such as `run_my_experiment.sh`. Replace the paths, labels, partition, account, and analysis options for your experiment.

    #!/usr/bin/env bash
    #SBATCH --job-name=my_peak_calling
    #SBATCH --time=24:00:00
    #SBATCH --mem=20G
    #SBATCH --cpus-per-task=1
    #SBATCH --partition=hpc_l40_b
    #SBATCH --output=my_peak_calling_%j.out
    #SBATCH --error=my_peak_calling_%j.err

    set -euo pipefail

    # Load the lab environment and activate the environment that provides Nextflow.
    source /path/to/your/lab/bashrc
    conda activate nextflow_three

    # Run from a new directory for this experiment. Outputs and Nextflow work files
    # will be created relative to this directory.
    cd /path/to/your/run_directory

    nextflow run /path/to/NEXPCP-Nextflow_Peak_Calling_Pipeline/call_peaks_analysis_pipeline.nf \
        -profile peak_calling_analysis \
        --control_bams '/path/to/bams/H1low_*{bam,bam.bai}' \
        --other_control_bams '/path/to/bams/dH1_*{bam,bam.bai}' \
        --wt_bams '/path/to/bams/Scrm_*{bam,bam.bai}' \
        --PE true \
        --macs2 true \
        --narrowPeak_data true \
        --plot_idr 0.4 \
        --return_idr 1 \
        --treatment_name 'H1low' \
        --masterPeak10kb true \
        --cpm_bigwig true \
        --hpc_partition 'hpc_l40_b' \
        --hpc_account '-A risc_hotel_bank'

Submit it from the cluster login node:

    sbatch run_my_experiment.sh

The SLURM directives at the top request resources for the Nextflow driver job. The pipeline's hpc_partition, hpc_account, and hpc_executor parameters set the executor, partition, and account for the Nextflow tasks submitted by that driver.

The example uses paired-end data and MACS2 narrow peaks. For single-end data, use --SE true instead of --PE true. For another caller or peak format, follow the combinations in the parameter reference.

### Resuming a run

For the first run, omit -resume. If a task fails and you correct the problem, rerun the same command from the same launch directory with -resume. Nextflow can then reuse completed tasks from that run. Starting in a different directory creates a different run context and prevents reuse of that work directory.

## Parameter reference

Parameters can be passed to Nextflow as --parameter value. Boolean options should be written explicitly as true or false. Quote file globs so that the shell passes the pattern to Nextflow unchanged.

### BAM inputs and read layout

| Parameter | Default | How to use it |
| --- | --- | --- |
| control_bams | bam_files/H1low_*{bam,bam.bai} | Glob for one experimental BAM group. The pipeline combines this group with other_control_bams. Replace with the BAM/BAI pair pattern for your data. |
| other_control_bams | bam_files/dH1_*{bam,bam.bai} | Glob for the additional experimental BAM group. Set it to your second group. If your experiment has no second group, override the lab-specific default with a quoted glob that matches no files, for example /path/to/empty_dir/*{bam,bam.bai}. |
| wt_bams | bam_files/Scrm_*{bam,bam.bai} | Glob for the WT/comparison BAM group. Replace with the matching BAM/BAI pair pattern. |
| PE | false | Set to true for paired-end reads. |
| SE | false | Set to true for single-end reads. Set exactly one of PE or SE to true. |
| control_igg | Lab-specific IgG BAM/BAI glob | IgG BAM and BAI pairs for the first group when using SICER2. |
| wt_igg | Lab-specific IgG BAM/BAI glob | IgG BAM and BAI pairs for the WT/comparison group when using SICER2. |

The BAM input channels are paired by filename. Do not pass only BAMs or only indexes. With SICER2, both IgG patterns must match the corresponding samples. The filename labels should be consistent across BAMs, indexes, and replicates.

### Peak caller, peak type, and IDR

| Parameter | Default | How to use it |
| --- | --- | --- |
| macs2 | false | Set to true to call peaks with MACS2. |
| macs3 | false | Set to true to call peaks with MACS3. |
| sicer2 | false | Set to true to call broad domains with SICER2. Supply control_igg and wt_igg patterns. |
| narrowPeak_data | false | Set to true when the selected MACS caller should produce/use narrowPeak files. |
| broadPeak_data | false | Set to true when the selected MACS caller should produce/use broadPeak files. |
| plot_idr | 0.05 | Soft IDR threshold shown in IDR plots. It controls the highlighted/reported subset in those plots. |
| return_idr | 1 | IDR threshold used for returned peaks. 1 keeps all peaks; a value such as 0.05 keeps peaks passing that IDR threshold. |
| treatment_name | null | Condition name used as the treatment of interest in differential analysis. Match the condition label parsed from the BAM filenames, including capitalization. |
| masterPeak100kb | false | Use 100 kb peak merging/resizing. |
| masterPeak30kb | false | Use 30 kb peak merging/resizing. |
| masterPeak10kb | false | Use 10 kb peak merging/resizing. |
| masterPeak1kb | false | Use 1 kb peak merging/resizing. |
| masterPeak500bp | false | Use 500 bp peak merging/resizing. |
| masterPeak100bp | false | Use 100 bp peak merging/resizing. |

Choose one peak caller (macs2, macs3, or sicer2) and, for MACS2/MACS3, choose the peak type that matches the data (narrowPeak_data or broadPeak_data). Choose one masterPeak... setting for the merge/resizing size. These options default to false, so select the one you want rather than assuming the pipeline will choose a size automatically.

plot_idr and return_idr do different jobs: plot_idr controls the soft threshold displayed in plots, while return_idr controls which peaks are returned for downstream analysis.

### Caller combinations

Use one caller per run. Examples of the caller-specific arguments are:

    # MACS2 narrow peaks
    --macs2 true --narrowPeak_data true

    # MACS3 broad peaks
    --macs3 true --broadPeak_data true

    # SICER2 with paired-end data and IgG controls
    --sicer2 true --PE true --control_igg '/path/to/igg/control_*{bam,bam.bai}' --wt_igg '/path/to/igg/wt_*{bam,bam.bai}'

For single-end SICER2 data, use --SE true instead of --PE true. Choose a masterPeak... size separately for downstream merging/resizing.

### BigWig normalization and SICER2 settings

| Parameter | Default | How to use it |
| --- | --- | --- |
| raw_bigwig | false | Select raw coverage BigWigs. |
| cpm_bigwig | false | Select CPM-normalized BigWigs. |
| rpgc_bigwig | false | Select RPGC-normalized BigWigs. |
| rpgc_num_effectiveGenomeSize | 2864785220 | Effective genome size passed to RPGC normalization. Replace it when using a different genome. |
| sicer2_fdr | 0.3 | SICER2 FDR threshold. |
| sicer2_gap_size | 2000 | SICER2 gap size in bases. |
| sicer2_window_size | 200 | SICER2 window size in bases. |

For BigWig normalization, set at most one of raw_bigwig, cpm_bigwig, and rpgc_bigwig to true. If all three remain false, the workflow uses its built-in fallback, which is not consistent in every branch. Use RPGC only with an effective genome size appropriate for your assembly. Also note that in the regular MACS workflow's raw_bigwig branch, the WT channel currently selects CPM BigWigs; review that branch before interpreting a raw-versus-CPM comparison.

### MultiQC and duplicate logs

| Parameter | Default | How to use it |
| --- | --- | --- |
| make_html_report | false in the config | Intended to enable or disable the MultiQC report. See the current behavior note below. |
| dups_log | [] | Intended to point to duplicate/QC log files. See the current behavior note below. |

Current behavior: the workflow tests make_html_report with an assignment, which makes the condition true instead of checking the parameter. Also, when dups_log is nonempty, the pipeline replaces the supplied path with ./dup_info/*_dups.log. To use this path, put the logs in a dup_info directory under the launch directory and pass a truthy value such as --dups_log true. Setting --make_html_report false currently does not reliably disable MultiQC.

### ATAC-seq and TSS options

| Parameter | Default | How to use it |
| --- | --- | --- |
| atac_analysis | false | Set to true to enable the additional ATAC-specific analysis branch. |
| control_ATAC_bigwig | Lab-specific BigWig | ATAC control BigWig used in signal-over-peak plots. |
| treatment_ATAC_bigwig | Lab-specific BigWig | ATAC treatment BigWig used in signal-over-peak plots. |
| control_ATAC_bam | Lab-specific BAM/BAI glob | ATAC control BAMs used for enrichment calculations. |
| treatment_ATAC_bam | Lab-specific BAM/BAI glob | ATAC treatment BAMs used for enrichment calculations. |
| up_ATAC_peaks_bed | Lab-specific BED | BED file of ATAC peaks classified as up-regulated. |
| down_ATAC_peaks_bed | Lab-specific BED | BED file of ATAC peaks classified as down-regulated. |
| nochange_ATAC_peaks_bed | Lab-specific BED | BED file of ATAC peaks classified as unchanged. |
| tss_enrich_atac | false | Set to true to calculate ATAC signal enrichment around transcription start sites. |
| enrichTSS_bed_region | Lab-specific BED | Gene/TSS BED regions used by the TSS enrichment process. Use a BED file matching the reference assembly. |

Set the ATAC BigWig, BAM, and peak BED parameters to files from your experiment when running the corresponding analysis. The pipeline currently has lab-specific defaults for these resources.

### Annotation, gene sets, and enrichment inputs

These parameters have file defaults in the pipeline script. Several point to existing lab data; override them when they do not match your experiment, organism, or genome build.

| Parameter | Default or expected file | How to use it |
| --- | --- | --- |
| ref_genome | Lab-specific FASTA | Reference genome FASTA used for peak calling and downstream processing. |
| ref_genome_size | Lab-specific .fai | FASTA index/contig-size file used by downstream tools. Keep it paired with ref_genome. |
| gtf_file | Lab-specific GTF | Gene annotation used for gene/peak analyses. |
| knownGene_bed_file | Lab-specific BED | KnownGene annotation BED used by gene-proximity analyses. |
| wtvs_lowup | Lab-specific BED | Up-regulated gene-body regions from the differential expression comparison corresponding to this experiment. |
| wtvs_lowdown_nochange | Lab-specific BED | Down-regulated or comparison gene-body regions used by the signal plotting workflow. |
| wtvs_lownochanging | Lab-specific BED | Unchanging gene-body regions from the same comparison. |
| proseq_up_genes | Lab-specific BED | Up-regulated Pro-seq gene/TSS BED. |
| proseq_down_genes | Lab-specific BED | Down-regulated Pro-seq gene/TSS BED. |
| proseq_unchanging_genes | Lab-specific BED | Unchanging Pro-seq gene/TSS BED. |
| rna_treatment_bam | Lab-specific BAM/BAI glob | Treatment Pro-seq or RNA-seq BAM/BAI pairs. The pipeline converts each BAM to a CPM BigWig and plots its signal over each nonempty differential peak BED emitted by the R parallel differential process. |
| rna_control_bam | Lab-specific BAM/BAI glob | Control Pro-seq or RNA-seq BAM/BAI pairs, plotted alongside treatment signal over the same differential peak BEDs. |
| histone_broad | Lab-specific *.broadPeak glob | Roadmap broad histone-state peak files. |
| histone_narrow | Lab-specific *.narrowPeak glob | Roadmap narrow histone-state peak files. |
| control_histone_signal | Lab-specific BAM/BAI glob | Histone signal BAMs used by the proximal/distal analysis in the narrowPeak path. This workflow is experimental/incomplete. |
| treatment_histone_signal | Lab-specific BAM/BAI glob | Treatment histone signal BAMs used by the proximal/distal analysis in the narrowPeak path. This workflow is experimental/incomplete. |
| bisulfate_bigwig | Lab-specific BigWig | Bisulfite/methylation BigWig used in signal plots. |
| cpg_islands_unmasked_bed | bin/cpgIslands_unmasked_real_islands.bed | CpG-island BED used by CpG overlap workflows. |

File patterns can be passed as quoted globs. BED, GTF, BigWig, BAM, and FASTA resources must all use the same genome assembly unless the workflow explicitly compares separate annotations.

The RNA/Pro-seq BigWigs are published in `bigwigs/rna_signal/`. The differential-peak heatmaps and profiles are published in `heatmaps/rna_signal_over_differential_peaks/`. Empty peak BED files are skipped.

### Parameters that are currently inactive

The following parameters are initialized in the main script but their channels are not connected to the active workflow calls. Changing them currently does not replace the generated in-pipeline data:

| Parameter | Intended input |
| --- | --- |
| meth_bed_file | Methylation BED file for the methylation enrichment workflow. |
| up_peaks_file | User-provided up-regulated peak BED. |
| down_peaks_file | User-provided down-regulated peak BED. |
| unchanging_peaks_file | User-provided unchanged peak BED. |
| master_peaks_file | User-provided master peak BED. |

The active plotting calls use peak files produced earlier in the pipeline. The methylation enrichment workflow and several external-peak calls are currently commented out. Parameters declared only in comments, including published_bam and the single-mark roadmap defaults h2az_broad, k20me1_broad, k27ac_broad, k27me3_broad, k36me3_broad, k4me1_broad, k4me2_broad, k4me3_broad, k79me2_broad, k9ac_broad, k9me1_broad, and k9me2_broad, are not active CLI inputs.

### SLURM and executor settings

These parameters are defined in the peak_calling_analysis profile in nextflow.config.

| Parameter | Default | How to use it |
| --- | --- | --- |
| hpc_executor | slurm | Nextflow executor for pipeline tasks. |
| hpc_partition | hpc_l40_b | SLURM queue/partition for Nextflow tasks. |
| hpc_account | -A risc_hotel_bank | SLURM account option passed to Nextflow tasks. Include the -A in the value, for example --hpc_account '-A risc_condo_bank'. |

The SBATCH partition in your run script applies to the driver job. hpc_partition applies to tasks submitted by Nextflow. The profile also defines task memory, time, CPU, and Apptainer container settings by process label. Use -profile peak_calling_analysis so these settings are loaded.

### PDF text scaling after the run

After the main workflow succeeds, the pipeline starts a second, local Nextflow run that scans the configured plot directory and writes PDF copies with scaled editable text.

| Parameter | Default | How to use it |
| --- | --- | --- |
| scale_plot_pdfs | true | Set to false to skip the post-run PDF scaling step. |
| plot_pdf_directory | ./ | Directory recursively scanned for PDFs, relative to the launch directory unless absolute. The default scans the run directory and skips work and .nextflow. |
| plot_text_fraction | 0.10 | Target median PDF font size as a fraction of the shorter page dimension. |
| scaled_pdf_output_dir | ./scaled_plot_pdfs | Where scaled copies are published. The process writes a scaled_pdfs subdirectory inside this directory. |

The source PDFs are preserved. PDF text must be editable; rasterized or outlined text is copied without font changes. Review the output for labels that overlap or extend beyond the original plot margins.

The local scaling process uses Python and pypdf. Install pypdf in the Python environment that Nextflow inherits before submitting the job:

    python3 -m pip install -r /path/to/pipeline/bin/requirements-pdf-text-scaling.txt

## Output locations

Outputs are published beneath the run directory, including directories such as bigwigs, heatmaps, peak_files, idr_results, nextflow_R_script_outputs, and atac_analysis. The exact directories depend on the selected caller and analyses. Scaled PDFs are written beneath the configured PDF output directory.

## Common problems

| Error or symptom | Check |
| --- | --- |
| input file name collision | Two or more files staged into one task have the same basename. Rename inputs so all replicate peak/BAM basenames are unique. |
| A file path does not exist | Replace lab-specific defaults with files readable from the cluster. Check the assembly and index match. |
| No peaks or no downstream IDR tasks | Check BAM filename fields, BAM/BAI pairing, caller selection, peak format, and that there are three replicates per group. |
| PDF scaling process cannot import pypdf | Install requirements in the Python environment used by the Nextflow local executor. |

For errors, inspect the .nextflow.log in the launch directory and the .command.sh/.command.err files in the reported task work directory.
