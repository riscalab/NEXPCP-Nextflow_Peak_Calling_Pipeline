nextflow.enable.dsl=2

params.pdf_directory = null
params.text_fraction = 0.015
params.scaled_pdf_output_dir = './scaled_plot_pdfs'

include { scale_pdf_outputs } from '../modules/scale_pdf_outputs'

workflow {
    if (!params.pdf_directory) {
        error "Missing required --pdf_directory"
    }

    scale_pdf_outputs(Channel.of(tuple(
        params.pdf_directory.toString(),
        params.text_fraction,
        params.scaled_pdf_output_dir.toString()
    )))
}
