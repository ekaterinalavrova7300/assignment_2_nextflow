#!/usr/bin/env nextflow

params.cutoff = null 
params.inputFile = null 


process filterGC {
	input:
	path Fasta
	val cutoff 

	output: 
	path "output.txt"

	script:
	"""
	#!/usr/bin/env Rscript
	data = readLines("${Fasta}")
	output = character()
	header = NULL
	seq = ""

	for (line in data){
		if (startsWith(line, ">")){
			if (!is.null(header)) {
				gc = sum(strsplit(seq, "")[[1]] %in% c("G", "C")) /nchar(seq)
				if (!is.na(gc) && gc > "${cutoff}") {
					output = c(output, header,seq)
				}
			}
			header = line 
			seq = ""
		} else {
			seq = paste0(seq, line)
		}
	}

	if (!is.null(header)) {
				gc = sum(strsplit(seq, "")[[1]] %in% c("G", "C")) /nchar(seq)
				if (!is.na(gc) && gc > ${cutoff}) {
					output = c(output, header,seq)
				}
			}
	
	writeLines(output, "output.txt")
	
	"""
}

	

workflow {
	inputfile = Channel.fromPath(params.inputFile)
	filtered_file = filterGC(inputfile, params.cutoff) 

}