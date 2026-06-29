process SPEED_TEST {
    publishDir "${params.output_dir}", mode: 'copy'
    conda 'conda-forge::speedtest-cli'
    output: path "speed_results.json"
    script: "speedtest-cli --json > speed_results.json"
}
