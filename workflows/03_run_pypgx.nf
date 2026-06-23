nextflow.enable.dsl = 2

include { PYPGX_CREATEINPUTVCF as STEP_1 } from './modules/nf-core/pypgx/createinputvcf/main.nf'
include { PYPGX_PREPAREDEPTHOFCOVERAGE as STEP_2 } from './modules/nf-core/pypgx/preparedepthofcoverage/main.nf'
include { PYPGX_COMPUTECONTROLSTATISTICS as STEP_3 } from './modules/nf-core/pypgx/computecontrolstatistics/main.nf'
include { PYPGX_RUNNGSPIPELINE as STEP_4 } from './modules/nf-core/pypgx/runngspipeline/main.nf'

// 87 pharmacogenes analysed in the comprehensive PGx report (PyPGx panel)
def pgx_genes = Channel.of(
    'ABCB1', 'ABCG2', 'ACYP2', 'ADRA2A', 'ADRB2', 'ANKK1', 'APOE', 'ATM', 'BCHE',
    'BDNF', 'CACNA1S', 'CFTR', 'COMT', 'CYP1A1', 'CYP1A2', 'CYP1B1', 'CYP2A13',
    'CYP2C8', 'CYP2C9', 'CYP2C19', 'CYP2F1', 'CYP2J2', 'CYP2R1', 'CYP2S1',
    'CYP2W1', 'CYP3A4', 'CYP3A5', 'CYP3A7', 'CYP3A43', 'CYP4A11', 'CYP4A22',
    'CYP4B1', 'CYP17A1', 'CYP19A1', 'CYP26A1', 'DBH', 'DPYD', 'DRD2', 'F2',
    'F5', 'GRIK1', 'GRIK4', 'GRIN2B', 'GSTP1', 'HTR1A', 'HTR2A', 'IFNL3',
    'ITGB3', 'ITPA', 'MTHFR', 'NAT1', 'NAT2', 'NUDT15', 'OPRK1', 'OPRM1', 'POR',
    'PTGIS', 'RARG', 'RYR1', 'SLC6A4', 'SLC15A2', 'SLC47A2', 'SLCO1B1', 'SLCO1B3',
    'SLCO2B1', 'TBXAS1', 'TPMT', 'UGT1A1', 'UGT1A6', 'UGT2B7', 'VKORC1', 'XPC',
    'CYP2A6', 'CYP2B6', 'CYP2D6', 'CYP2E1', 'CYP4F2',
    'G6PD', 'GSTM1', 'SLC22A2', 'SLC28A3',
    'SULT1A1', 'UGT1A4', 'UGT2B15'
)

workflow {
    def meta = [id: params.sample_id]
    def meta2 = [id: 'reference_genome', version: 'hg38']

    bam_channel = Channel.of([meta, file(params.input_bam), file(params.input_bai)])
    fasta_channel = Channel.of([meta2, file(params.reference_fasta)])
    control_gene_channel = Channel.of(params.control_gene)
    resource_bundle_val = Channel.value([meta2, file(params.resource_bundle)])

    STEP_1(bam_channel, fasta_channel)
    STEP_2(bam_channel)
    STEP_3(bam_channel, control_gene_channel)

    combined_data = STEP_1.out.vcf
        .join(STEP_1.out.tbi, by: 0)
        .join(STEP_2.out.coverage, by: 0)
        .join(STEP_3.out.control_stats, by: 0)

    step4_input = combined_data
        .combine(pgx_genes)
        .map { sample_meta, vcf, tbi, coverage, control_stats, pgx_gene ->
            tuple(sample_meta, vcf, tbi, coverage, control_stats, pgx_gene)
        }

    STEP_4(step4_input, resource_bundle_val)

    versions = STEP_1.out.versions
        .mix(STEP_2.out.versions)
        .mix(STEP_3.out.versions)
        .mix(STEP_4.out.versions)
        .collectFile(name: 'software_versions.yml')
}
