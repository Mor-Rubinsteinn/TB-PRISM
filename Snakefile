import os
dirs = [
    'bed_intersection', 'calling', 'snp_filter', 'snp_bgzip',
    'snp_normalization', 'change_chr_name1', 'snp_norm_bgzip',
    'who_snp_intersection', 'bgzip_local_mutations_vcf',
    'index_local_mutations_vcf', 'local_snp_intersection',
    'change_chr_name2', 'who_local_intersect_bgzip',
    'local_intersection_bgzip', 'annotation', 'move'
]
for d in dirs:
    # print(f'Creating snakemake_logs/{d}')
    os.makedirs(f'snakemake_logs/{d}', exist_ok=True)
    # print(f'Done')


names, = glob_wildcards('GATK_Bam/{sample}.gatk.bam')

# final output
rule all:
    input:
       expand('new_variants/{sample}_new_ann_filter.vcf', sample=names),
       expand('all_samples_variants/{sample}_norm.vcf', sample=names)

rule final_vcf_directories:
    input:
    output:
      dir1 = 'all_samples_variants',
      dir2 = 'new_variants'
    params:
      dir1 = 'all_samples_variants',
      dir2 = 'new_variants'
    shell:
        '''
        mkdir {params.dir1}
        mkdir {params.dir2}
        '''

rule bed_intersection:
    input:
        bam = 'GATK_Bam/{sample}.gatk.bam',
        bai = 'GATK_Bam/{sample}.gatk.bai'
    output:
        '{sample}_proc.bam'
    params:
        bedfile = '../../resistance_catalog/resistance_mtbseqname_50upstream.bed'    
    log:
        'snakemake_logs/bed_intersection/{sample}.log'
    shell:
        '''
        samtools view -b -h -L {params.bedfile} {input.bam} > {output}  2> {log}
        
        '''
    
rule calling:
    input:
        file = '{sample}_proc.bam'
    output:
        '{sample}_raw.vcf'
    params:
        reference = '../../M._tuberculosis_H37Rv_2015-11-13.fasta'
    log:
        'snakemake_logs/calling/{sample}.log'
    shell:
        '''
        samtools index {input}  2> {log}
        freebayes -f {params.reference} {input.file} > {output}  2>> {log}
        # freebayes -f {params.reference} -p 50 --pooled-discrete  {input.file} > {output}  2>> {log}
        rm -rf {input.file}  2>> {log}
        '''

rule snp_filter:
    input:
        '{sample}_raw.vcf'
    output:
        '{sample}_filtered.vcf'
    log:
        'snakemake_logs/snp_filter/{sample}.log'
    shell:
        '''
        vcftools --vcf {input} --minQ 30 --minDP 3 --recode --recode-INFO-all --stdout > {output} 2> {log}
        rm -rf {input} 2>> {log}
        '''

rule snp_bgzip:
    input:
        '{sample}_filtered.vcf'
    output:
        '{sample}_filtered.vcf.gz'
    log:
        'snakemake_logs/snp_bgzip/{sample}.log'
    shell:
        '''
        bgzip -f {input} > {output} 2> {log}
        '''
        
rule snp_normalization:
    input:
        '{sample}_filtered.vcf.gz'
    output:
        '{sample}_norm.vcf'
    params:
        reference = '../../M._tuberculosis_H37Rv_2015-11-13.fasta'
    log:
        'snakemake_logs/snp_normalization/{sample}.log'
    shell:
        '''
        tabix -p vcf {input} -f 2> {log}
        bcftools norm -f {params.reference} {input} --output {output} 2>> {log}
        rm -rf {input} 2>> {log}
        '''

# Chaninging chromosome name in the input file from the one obtained from MTBseq to the one in the WHO cataloge, so we can compare them
rule change_chr_name1:
    input:
        '{sample}_norm.vcf'
    output:
        '{sample}_norm_renamed.vcf'
    log:
        'snakemake_logs/change_chr_name1/{sample}.log'
    shell:
        '''
        cat {input} | sed 's/^M.tuberculosis_H37Rv/NC_000962.3/' > {output} 2> {log}
        '''

rule snp_norm_bgzip:
    input:
        '{sample}_norm_renamed.vcf'
    output:
        '{sample}_norm_renamed.vcf.gz'
    log:
        'snakemake_logs/snp_norm_bgzip/{sample}.log'
    shell:
        '''
        bgzip -f {input} > {output} 2> {log}
        '''

# Filter out intersection with WHO database of mutations
rule who_snp_intersection:
    input:
        '{sample}_norm_renamed.vcf.gz'
    output:
        file = '{sample}_who_intersect/0000.vcf.gz'
    params:
        dir = '{sample}_who_intersect',
        who_vcf = '../../resistance_catalog/WHO_7Sep2023.vcf.gz'
    log:
        'snakemake_logs/who_snp_intersection/{sample}.log'
    shell:
        '''
        tabix -p vcf {input} -f 2> {log}
        bcftools isec -p {params.dir} -Ov {input} {params.who_vcf} 2>> {log}
        bgzip -f {params.dir}/0000.vcf > {output} 2>> {log}
        '''

rule bgzip_local_mutations_vcf:
    input:
        '../../resistance_catalog/local.vcf'
    output:
        '../../resistance_catalog/local.vcf.gz'
    log:
        'snakemake_logs/bgzip_local_mutations_vcf/bgzip_local_mutations_vcf.log'
    shell:
        '''
        bgzip -f --keep {input} 2> {log}
        '''

rule index_local_mutations_vcf:
    input:
        '../../resistance_catalog/local.vcf.gz'
    output:
        '../../resistance_catalog/local.vcf.gz.tbi'
    log:
        'snakemake_logs/index_local_mutations_vcf/index_local_mutations_vcf.log'
    shell:
        '''
          tabix -p vcf {input} -f 2> {log}
        '''


# Filter out intersection with local database of mutations
rule local_snp_intersection:
    input:
        sample_vcf = '{sample}_who_intersect/0000.vcf.gz', 
        local_vcf = '../../resistance_catalog/local.vcf.gz',
        local_vcf_tbi = '../../resistance_catalog/local.vcf.gz.tbi'
    output:
        file = '{sample}_who_local_intersect/0000.vcf'
    params:
        dir = '{sample}_who_local_intersect',
        local_vcf = '../../resistance_catalog/local.vcf.gz'
    log:
        'snakemake_logs/local_snp_intersection/{sample}.log'
    shell:
        '''
        tabix -p vcf {input.sample_vcf} -f 2> {log}
        bcftools isec -p {params.dir} -Ov {input.sample_vcf} {input.local_vcf} 2>> {log}
	'''

# Chaninging chromosome name in the input file from the one in the WHO  cataloge to the one in the file used for annotation
rule change_chr_name2:
    input:
        '{sample}_who_local_intersect/0000.vcf'
    output:
        '{sample}_who_local_intersect/{sample}_new_renamed.vcf'
    log:
        'snakemake_logs/change_chr_name2/{sample}.log'
    shell:
        '''
        cat {input} | sed 's/^NC_000962.3/Chromosome/' > {output} 2> {log}
        '''

rule who_local_intersect_bgzip:
    input:
        '{sample}_who_local_intersect/{sample}_new_renamed.vcf'
    output:
        '{sample}_who_local_intersect/{sample}_new_renamed.vcf.gz'
    log:
        'snakemake_logs/who_local_intersect_bgzip/{sample}.log'
    shell:
        '''
        bgzip -f {input} > {output} 2> {log}
        '''

rule annotation:
    input:
        '{sample}_who_local_intersect/{sample}_new_renamed.vcf.gz'
    output:
        '{sample}_who_local_intersect/{sample}_new_annotated.vcf'
    log:
        'snakemake_logs/annotation/{sample}.log'
    shell:
        '''
        snpeff -v Mycobacterium_tuberculosis_h37rv {input} > {output} 2> {log}
        '''

rule move:
    input:
        snps = '{sample}_norm.vcf',
        new_snps = '{sample}_who_local_intersect/{sample}_new_annotated.vcf'
    output:
        snps_new_pos = 'all_samples_variants/{sample}_norm.vcf',
        new_snps_new_pos = 'new_variants/{sample}_new_ann_filter.vcf'
    params:
        old_dir1 = '{sample}_who_intersect',
        old_dir2 = '{sample}_who_local_intersect',
        old_file1 = '{sample}_norm_renamed.vcf.gz',
        old_file2 = '{sample}_norm_renamed.vcf.gz.tbi',
        old_file3 = '{sample}_proc.bam.bai',
        old_file4 = '{sample}_filtered.vcf.gz.tbi',
        local_vcf = '../../resistance_catalog/local.vcf.gz',
        local_vcf_tbi = '../../resistance_catalog/local.vcf.gz.tbi'
    log:
        'snakemake_logs/move/{sample}.log'
    shell:
        '''
        mv {input.snps} {output.snps_new_pos} 2> {log}
        mv {input.new_snps} {output.new_snps_new_pos} 2>> {log}
        rm -rf {params.old_dir1} {params.old_dir2} {params.old_file1} {params.old_file2} {params.old_file3} {params.old_file4} {params.local_vcf} {params.local_vcf_tbi} 2>> {log}

        '''
