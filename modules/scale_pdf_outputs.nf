process scale_pdf_outputs {
    conda '/ru-auth/local/home/rjohnson/miniconda3/envs/python_w_packages_rj'
    tag { pdf_directory }
    executor 'local'
    label 'normal_big_resources'
    publishDir params.scaled_pdf_output_dir, mode: 'copy', overwrite: true

    input:
    tuple val(pdf_directory), val(text_fraction), val(output_directory)

    output:
    path('scaled_pdfs'), emit: scaled_pdfs

    script:
    """
    python3 -c 'import sys, pypdf; print("PDF scaler Python:", sys.executable, "pypdf:", pypdf.__version__)'
    python3 "${projectDir}/scale_pdf_text.py" \
        "${pdf_directory}" \
        --fraction "${text_fraction}" \
        --output scaled_pdfs \
        --exclude "${output_directory}"
    """
}
