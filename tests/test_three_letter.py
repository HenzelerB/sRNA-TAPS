from srnataps.three_letter import convert_fastq, convert_reference


def test_convert_reference_preserves_headers_and_coordinates(tmp_path):
    source = tmp_path / "genome.fa"
    source.write_text(">chr1\nACGTCCGA\n")
    c2t = tmp_path / "c2t.fa"
    g2a = tmp_path / "g2a.fa"

    convert_reference(source, c2t, g2a)

    assert c2t.read_text() == ">chr1\nATGTTTGA\n"
    assert g2a.read_text() == ">chr1\nACATCCAA\n"


def test_convert_fastq_preserves_quality_and_converts_only_sequence(tmp_path):
    source = tmp_path / "reads.fastq"
    source.write_text("@read1 comment\nACCG\n+\nCDEF\n")
    output = tmp_path / "converted.fastq"

    count = convert_fastq(source, output)

    assert count == 1
    assert output.read_text() == "@read1 comment\nATTG\n+\nCDEF\n"


def test_restore_reverse_complements_reverse_strand_reads(tmp_path):
    import pysam
    from srnataps.three_letter import restore_best_alignments

    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    fastq = tmp_path / "reads.fq"
    # original read in sense orientation; aligns to the reverse strand
    fastq.write_text("@r1\nACAGCT\n+\nABCDEF\n@r2\nTTGACC\n+\nFEDCBA\n")

    def bam(path, name, seq, reverse):
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = seq
            a.flag = 16 if reverse else 0
            a.reference_id = 0
            a.reference_start = 10
            a.mapping_quality = 255
            a.cigarstring = f"{len(seq)}M"
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.set_tag("NM", 0)
            out.write(a)

    plus, minus, out = tmp_path / "plus.bam", tmp_path / "minus.bam", tmp_path / "out.bam"
    bam(plus, "r2", "TTGATT", False)
    bam(minus, "r1", "AGTTGT", True)
    restore_best_alignments(fastq, plus, minus, out)
    reads = {r.query_name: r for r in pysam.AlignmentFile(out, "rb")}
    assert reads["r1"].is_reverse
    assert reads["r1"].query_sequence == "AGCTGT"          # reverse complement of ACAGCT
    assert pysam.qualities_to_qualitystring(reads["r1"].query_qualities) == "FEDCBA"
    assert reads["r2"].query_sequence == "TTGACC"          # forward reads unchanged
