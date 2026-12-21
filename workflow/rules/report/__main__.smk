include: "__functions__.smk"
include: "align.smk"
include: "call.smk"
include: "compare.smk"
include: "genotype.smk"
include: "mock.smk"
include: "preprocess.smk"
include: "reads.smk"
include: "reference.smk"


rule report:
    """Generate the report of every module that runs with the settings of this project"""
    input:
        rules.report__align.output,
        rules.report__call.output,
        rules.report__compare.output if GENOME else [],
        rules.report__genotype.output if EXISTING_MOCK else [],
        rules.report__mock.output,
        rules.report__preprocess.output,
        rules.report__reads.output,
        rules.report__reference.output if GENOME else [],


rule report_align:
    """Report on the module align"""
    input:
        rules.report__align.output,


rule report_call:
    """Report on the module call"""
    input:
        rules.report__call.output,


rule report_compare:
    """Report on the module compare"""
    input:
        rules.report__compare.output,


rule report_genotype:
    """Report on the module genotype"""
    input:
        rules.report__genotype.output,


rule report_mock:
    """Report on the module mock"""
    input:
        rules.report__mock.output,


rule report_preprocess:
    """Report on the module preprocess"""
    input:
        rules.report__preprocess.output,


rule report_reads:
    """Report on the module reads"""
    input:
        rules.report__reads.output,


rule report_reference:
    """Report on the module reference"""
    input:
        rules.report__reference.output,
