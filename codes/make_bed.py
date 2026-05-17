import gzip

annotation_archive = "human_gene_annotation.tsv.gz"
bed_output = "tss.bed"

with gzip.open(annotation_archive, 'rt') as annotation_file, open(bed_output, 'w') as bed_file:
    _ = annotation_file.readline()

    entries_written = 0
    entries_skipped = 0

    for line in annotation_file:
        record_fields = line.strip().split('\t')
        if len(record_fields) < 8:
            entries_skipped += 1
            continue

        chromosome = "chr" + record_fields[4]
        tss_position = record_fields[7]
        strand = record_fields[5]
        gene_name = record_fields[6]

        if not gene_name.strip() or not chromosome.strip():
            entries_skipped += 1
            continue

        try:
            tss = int(tss_position)
        except ValueError:
            entries_skipped += 1
            continue

        tss_end = tss + 1
        locus_identifier = f"{chromosome}@{tss}-{tss_end}|{gene_name}"
        bed_file.write(f"{chromosome}\t{tss}\t{tss_end}\t{locus_identifier}\t.\t{strand}\n")
        entries_written += 1

print(f"Done! Written: {entries_written} entries, Skipped: {entries_skipped}")
print(f"BED file saved to: {bed_output}")