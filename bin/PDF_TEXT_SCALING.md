# PDF text scaling in Nextflow

The main pipeline starts a small, separate Nextflow run after all main pipeline
tasks complete successfully. That run executes the scale_pdf_outputs process,
which scans the configured plot directory recursively. No channels from the
plotting processes need to be wired into the post-processing module.

The defaults scan the Nextflow launch directory and write scaled PDFs to
./scaled_plot_pdfs/scaled_pdfs, preserving the paths beneath the scanned
directory. Change these settings on the main pipeline command line if needed:

    --plot_pdf_directory ./heatmaps
    --scaled_pdf_output_dir ./slide_ready_pdfs
    --plot_text_fraction 0.015
    --scale_plot_pdfs false

Install the pypdf dependency once in the Python environment inherited by
Nextflow's local executor:

    python3 -m pip install -r bin/requirements-pdf-text-scaling.txt

The default target is a median text size equal to 1.5% of the shorter page
dimension, clamped to 7.5-10 points. For example, an 8 x 10 inch PDF page has
an 8.64 point target. The script only enlarges text, limits the size increase
to 2x, and caps individual fonts at 24 points. These bounds avoid the huge
labels caused by treating 10% of a page dimension as a literal font size, while
keeping the original size hierarchy for most plot text.

The scaler preserves original PDFs and only changes editable PDF text.
Rasterized text or text converted to vector outlines is copied unchanged. Since
the scaler edits font sizes without changing the plot's text positions, very
dense plots may still have some overlapping labels. The 2x and 24-point caps
limit that risk; review scaled PDFs before using them in slides.
