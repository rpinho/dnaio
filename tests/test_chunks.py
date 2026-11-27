import gzip
import struct
import textwrap

from pytest import mark, raises
from io import BytesIO

import dnaio
from dnaio import UnknownFileFormat, FileFormatError
from dnaio._core import paired_fastq_heads
from dnaio.chunks import (
    _bam_head,
    _fastq_head,
    _fasta_head,
    read_chunks,
    read_paired_chunks,
    _paired_fasta_heads,
)


def test_fasta_head():
    assert _fasta_head(b"") == 0
    assert _fasta_head(b">1\n") == 0
    assert _fasta_head(b">1\n3") == 0
    assert _fasta_head(b">1\n3\n") == 0
    assert _fasta_head(b">1\n3\n>") == 5
    assert _fasta_head(b">1\n3\n>6") == 5
    assert _fasta_head(b">1\n3\n>6\n") == 5
    assert _fasta_head(b">1\n3\n>6\n8") == 5
    assert _fasta_head(b">1\n3\n>6\n8\n") == 5
    assert _fasta_head(b">1\n3\n>6\n8\n0") == 5
    assert _fasta_head(b">1\n3\n>6\n8\n0\n") == 5
    assert _fasta_head(b">1\n3\n>6\n8\n0\n>") == 12


def test_fasta_head_with_comment():
    assert _fasta_head(b"#") == 0
    assert _fasta_head(b"#\n") == 0
    assert _fasta_head(b"#\n>") == 2
    assert _fasta_head(b"#\n>3") == 2
    assert _fasta_head(b"#\n>3\n") == 2
    assert _fasta_head(b"#\n>3\n5") == 2
    assert _fasta_head(b"#\n>3\n5\n") == 2
    assert _fasta_head(b"#\n>3\n5\n>") == 7


def test_bam_head():
    assert _bam_head(struct.pack("<Ix", 32)) == 0
    assert _bam_head(struct.pack("<I32x", 32)) == 36
    assert _bam_head(struct.pack("<I32xI32x", 32, 33)) == 36
    assert _bam_head(struct.pack("<I32xI33x", 32, 33)) == 73


def test_paired_fasta_heads():
    def pheads(buf1, buf2):
        return _paired_fasta_heads(buf1, buf2, len(buf1), len(buf2))

    assert pheads(b"", b"") == (0, 0)
    assert pheads(b">r", b">r") == (0, 0)
    assert pheads(b">r\nA\n>s", b">r") == (0, 0)
    assert pheads(b">r\nA\n>s", b">r\nCT\n>s") == (5, 6)
    assert pheads(b">r\nA\n>s\nG\n>t\n", b">r\nCT\n>s") == (5, 6)

    buf1 = textwrap.dedent("""
        >1
        a
        b
        >2
        c
        >3
        uv
        """).strip().encode()
    buf2 = textwrap.dedent("""
        >1
        def
        >2
        gh
        i
        >3
        """).strip().encode()

    assert pheads(buf1, buf2) == (
        len(b">1\na\nb\n>2\nc\n"),
        len(b">1\ndef\n>2\ngh\ni\n"),
    )


def test_paired_fastq_heads():
    buf1 = b"first\nsecond\nthird\nfourth\nfifth"
    buf2 = b"a\nb\nc\nd\ne\nf\ng"
    assert paired_fastq_heads(buf1, buf2, len(buf1), len(buf2)) == (
        len(b"first\nsecond\nthird\nfourth\n"),
        len(b"a\nb\nc\nd\n"),
    )

    assert paired_fastq_heads(b"abc", b"def", 3, 3) == (0, 0)
    assert paired_fastq_heads(b"abc\n", b"def", 4, 3) == (0, 0)
    assert paired_fastq_heads(b"abc", b"def\n", 3, 4) == (0, 0)
    assert paired_fastq_heads(b"\n\n\n\n", b"\n\n\n\n", 4, 4) == (4, 4)


def test_fastq_head():
    assert _fastq_head(b"") == 0
    assert _fastq_head(b"A\n") == 0
    assert _fastq_head(b"A\nB") == 0
    assert _fastq_head(b"A\nB\n") == 0
    assert _fastq_head(b"A\nB\nC") == 0
    assert _fastq_head(b"A\nB\nC\n") == 0
    assert _fastq_head(b"A\nB\nC\nD") == 0
    assert _fastq_head(b"A\nB\nC\nD\n") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\n") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\n") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG\n") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG\nH") == 0
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG\nH\n") == 16
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG\nH\nI") == 16
    assert _fastq_head(b"A\nB\nC\nD\nE\nF\nG\nH\nI\n") == 16


def test_read_paired_chunks_empty_input(tmp_path):
    empty_fastq = tmp_path / "empty.fastq"
    empty_fastq.write_text("")
    with open(empty_fastq, "rb") as f1:
        with open(empty_fastq, "rb") as f2:
            chunks = list(read_paired_chunks(f1, f2))
    assert len(chunks) == 0


def test_read_paired_chunks_fastq():
    with open("tests/data/paired.1.fastq", "rb") as f1:
        with open("tests/data/paired.2.fastq", "rb") as f2:
            for c1, c2 in read_paired_chunks(f1, f2, buffer_size=128):
                print(c1, c2)


def test_paired_chunks_fasta(tmp_path):
    for i in (1, 2):
        with dnaio.open(f"tests/data/paired.{i}.fastq") as infile:
            with dnaio.open(tmp_path / f"{i}.fasta", mode="w") as outfile:
                for record in infile:
                    record.qualities = None
                    outfile.write(record)

    expected1 = (tmp_path / "1.fasta").read_bytes()
    expected2 = (tmp_path / "2.fasta").read_bytes()
    chunks = []
    with open(tmp_path / "1.fasta", "rb") as r1:
        with open(tmp_path / "2.fasta", "rb") as r2:
            for c1, c2 in read_paired_chunks(r1, r2, buffer_size=128):
                chunks.append((c1.tobytes(), c2.tobytes()))
    assert chunks == [
        (expected1[:127], expected2[:126]),
        (b"", b""),
        (expected1[127:], expected2[126:]),
    ]


def test_paired_chunks_fasta_record_exceeds_buffer():
    buf1 = b">r1\nACGT\n>r2\nACGT\n"
    buf2 = b">r1\n" + b"A" * 120 + b"\n>r2\nTTTT\n"
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(buf1), BytesIO(buf2), buffer_size=100))
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(buf2), BytesIO(buf1), buffer_size=100))


def test_paired_chunks_fastq_record_exceeds_buffer():
    buf1 = b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n"
    buf2 = b"@r1\n" + b"A" * 60 + b"\n+\n" + b"I" * 60 + b"\n@r2\nTTTT\n+\nIIII\n"
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(buf1), BytesIO(buf2), buffer_size=100))
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(buf2), BytesIO(buf1), buffer_size=100))


def test_paired_chunks_fasta_different_number_of_records():
    rec = b">r\nACGT\n"
    for n1, n2, bs in [(1, 10, 30), (10, 1, 30), (1, 2, 128), (2, 1, 128)]:
        with raises(FileFormatError, match="more data found in the other file"):
            list(
                read_paired_chunks(BytesIO(rec * n1), BytesIO(rec * n2), buffer_size=bs)
            )


def test_paired_chunks_fastq_missing_trailing_newline():
    r1 = b"@r1/1\nACGT\n+\nIIII\n@r2/1\nTGCA\n+\nHHHH"
    r2 = b"@r1/2\n" + b"C" * 80 + b"\n+\n" + b"I" * 80 + b"\n@r2/2\nGGGG\n+\nHHHH"
    for bs in (180, 200, 1024):
        chunks = [
            (c1.tobytes(), c2.tobytes())
            for c1, c2 in read_paired_chunks(BytesIO(r1), BytesIO(r2), buffer_size=bs)
        ]
        assert all(c1 and c2 for c1, c2 in chunks)
        assert b"".join(c1 for c1, _ in chunks) == r1
        assert b"".join(c2 for _, c2 in chunks) == r2

    # Single-record FASTQ without trailing newline
    s1 = b"@r1/1\nACGT\n+\nIIII"
    s2 = b"@r1/2\nTGCA\n+\nHHHH"
    chunks = [
        (c1.tobytes(), c2.tobytes())
        for c1, c2 in read_paired_chunks(BytesIO(s1), BytesIO(s2), buffer_size=64)
    ]
    assert chunks == [(s1, s2)]


def test_paired_chunks_fastq_truncated_tail():
    valid_term = b"@v\nG\n+\nK\n"
    valid_unterm = b"@v\nG\n+\nK"
    truncated = [
        b"@v\n",
        b"@v",
        b"@v\nAGT\n",
        b"@v\nAGT",
        b"@v\nAGT\n+\n",
        b"@v\nAGT\n+",
    ]
    for trunc in truncated:
        for valid in (valid_term, valid_unterm):
            with raises(FileFormatError, match="Premature end of paired-end input"):
                list(read_paired_chunks(BytesIO(trunc), BytesIO(valid), buffer_size=64))
            with raises(FileFormatError, match="Premature end of paired-end input"):
                list(read_paired_chunks(BytesIO(valid), BytesIO(trunc), buffer_size=64))
    for t1 in (b"@v\n", b"@v\nAGT\n", b"@v\nAGT\n+\n"):
        for t2 in (b"@v\n", b"@v\nG\n", b"@v\nG\n+\n"):
            with raises(FileFormatError, match="Premature end of paired-end input"):
                list(read_paired_chunks(BytesIO(t1), BytesIO(t2), buffer_size=64))


def test_paired_chunks_fastq_partial_quality_witness():
    r1 = BytesIO(b"@v\nAGT\n+\nK")
    r2 = BytesIO(b"@v\nG\n+\nK\n")
    with raises(FileFormatError, match="Premature end of paired-end input"):
        next(read_paired_chunks(r1, r2, buffer_size=64))


@mark.parametrize("eol", (b"\n", b"\r\n"))
@mark.parametrize("with_prefix", (False, True))
def test_paired_chunks_fastq_every_partial_quality(eol, with_prefix):
    prefix = eol.join((b"@p", b"C", b"+", b"!", b""))
    header = eol.join((b"@q", b"AGTC", b"+q", b""))
    quality = b"K@+!"
    final = header + quality
    other = eol.join((b"@q", b"G", b"+", b"K", b""))
    cap = len(final) + len(eol)
    if with_prefix:
        final = prefix + final
        other = prefix + other

    for size in (cap, 64):
        for valid in ((final, other), (other, final)):
            chunks = [
                (bytes(a), bytes(b))
                for a, b in read_paired_chunks(*map(BytesIO, valid), buffer_size=size)
            ]
            assert tuple(map(b"".join, zip(*chunks))) == valid
        for missing in range(1, len(quality)):
            short = final[:-missing]
            for mates in ((short, other), (other, short), (short, short)):
                chunks = read_paired_chunks(*map(BytesIO, mates), buffer_size=size)
                if with_prefix:
                    assert tuple(map(bytes, next(chunks))) == (prefix, prefix)
                with raises(FileFormatError, match="Premature end of paired-end input"):
                    next(chunks)


def test_paired_chunks_exact_fit_final_record():
    # Exact-fit FASTA (12/11, 11/12, 12/12 at buffer_size=12)
    fa12 = b">a\nAAAAAAAA\n"
    fa11 = b">a\nTTTTTTT\n"
    for r1, r2 in ((fa12, fa11), (fa11, fa12), (fa12, fa12)):
        chunks = [
            (c1.tobytes(), c2.tobytes())
            for c1, c2 in read_paired_chunks(BytesIO(r1), BytesIO(r2), buffer_size=12)
        ]
        assert chunks == [(b"", b""), (r1, r2)]

    # Exact-fit FASTQ (13/13, 13/12, 12/13 at buffer_size=13; 12/12 at buffer_size=12)
    fq13 = b"@a\nAAA\n+\nIII\n"
    fq12 = b"@a\nTTT\n+\nHHH"
    for r1, r2, bs in (
        (fq13, fq13, 13),
        (fq13, fq12, 13),
        (fq12, fq13, 13),
        (fq12, fq12, 12),
    ):
        chunks = [
            (c1.tobytes(), c2.tobytes())
            for c1, c2 in read_paired_chunks(BytesIO(r1), BytesIO(r2), buffer_size=bs)
        ]
        assert chunks == [(r1, r2)]

    # 1 byte over buffer_size raises ValueError
    fa13 = b">a\nAAAAAAAAA\n"
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(fa13), BytesIO(fa12), buffer_size=12))
    with raises(ValueError, match="do not fit into buffer"):
        list(read_paired_chunks(BytesIO(fq13), BytesIO(fq12), buffer_size=12))

    # Full buffer followed by extra record while mate hits EOF raises FileFormatError
    with raises(FileFormatError, match="File 2 ended"):
        list(
            read_paired_chunks(
                BytesIO(fa12 + b">b\nC\n"), BytesIO(fa12), buffer_size=12
            )
        )
    with raises(FileFormatError, match="File 2 ended"):
        list(
            read_paired_chunks(
                BytesIO(fq13 + b"@b\nC\n+\nI\n"), BytesIO(fq12), buffer_size=13
            )
        )


class _ShortReader(BytesIO):
    """Return at most `step` bytes per readinto() call."""

    def __init__(self, data: bytes, step: int):
        super().__init__(data)
        self._step = step

    def readinto(self, b):
        return super().readinto(memoryview(b)[: self._step])


def _paired_chunk_bytes(r1, r2, buffer_size):
    return [
        (c1.tobytes(), c2.tobytes())
        for c1, c2 in read_paired_chunks(r1, r2, buffer_size=buffer_size)
    ]


def test_paired_chunks_fasta_nonfinal_exact_fit_record():
    # A FASTA record that exactly fills the buffer and is followed by more
    # records is complete; it must be yielded, not rejected as too large.
    fa12 = b">a\nAAAAAAAA\n"
    short = b">a\nT\n"
    b = b">b\nC\n"
    for recs1, recs2 in (
        ([fa12, fa12], [fa12, fa12]),
        ([fa12, fa12, fa12], [fa12, fa12, fa12]),
        ([fa12, b], [short, b]),
        ([short, b], [fa12, b]),
        ([short, b, b], [fa12, b, b]),
    ):
        r1, r2 = b"".join(recs1), b"".join(recs2)
        for step1, step2 in ((None, None), (1, 1), (5, 7)):
            f1 = BytesIO(r1) if step1 is None else _ShortReader(r1, step1)
            f2 = BytesIO(r2) if step2 is None else _ShortReader(r2, step2)
            chunks = _paired_chunk_bytes(f1, f2, 12)
            assert b"".join(c1 for c1, _ in chunks) == r1
            assert b"".join(c2 for _, c2 in chunks) == r2
            # every chunk pair ends on matching record boundaries
            n1 = n2 = 0
            for c1, c2 in chunks:
                assert bool(c1) == bool(c2)
                n1 += c1.count(b"\n>") + bool(c1)
                n2 += c2.count(b"\n>") + bool(c2)
                assert n1 == n2
    assert _paired_chunk_bytes(BytesIO(fa12 + fa12), BytesIO(fa12 + fa12), 12) == [
        (b"", b""),
        (fa12, fa12),
        (b"", b""),
        (fa12, fa12),
    ]


def test_paired_chunks_fastq_nonfinal_exact_fit_record():
    fq13 = b"@a\nAAA\n+\nIII\n"
    b = b"@b\nC\n+\nI\n"
    for recs1, recs2 in (
        ([fq13, fq13], [fq13, fq13]),
        ([fq13, b], [b"@a\nT\n+\nI\n", b]),
    ):
        r1, r2 = b"".join(recs1), b"".join(recs2)
        for step1, step2 in ((None, None), (1, 1), (5, 7)):
            f1 = BytesIO(r1) if step1 is None else _ShortReader(r1, step1)
            f2 = BytesIO(r2) if step2 is None else _ShortReader(r2, step2)
            chunks = _paired_chunk_bytes(f1, f2, 13)
            assert all(c1 and c2 for c1, c2 in chunks)
            assert b"".join(c1 for c1, _ in chunks) == r1
            assert b"".join(c2 for _, c2 in chunks) == r2


def test_paired_chunks_fasta_nonfinal_exact_fit_count_mismatch():
    fa12 = b">a\nAAAAAAAA\n"
    b = b">b\nC\n"
    # File 1 has one record more than file 2
    for r2 in (fa12, b">a\nT\n"):
        with raises(FileFormatError, match="File 2 ended"):
            list(read_paired_chunks(BytesIO(fa12 + b), BytesIO(r2), buffer_size=12))
    # Nonfinal record one byte over the buffer size
    with raises(ValueError, match="do not fit into buffer"):
        list(
            read_paired_chunks(
                BytesIO(b">a\nAAAAAAAAA\n" + b),
                BytesIO(fa12 + b),
                buffer_size=12,
            )
        )


def test_paired_chunks_mixed_formats():
    fq = b"@r1\nACGT\n+\nIIII\n"
    fa = b">r1\nACGT\n"
    with raises(FileFormatError, match="same format"):
        list(read_paired_chunks(BytesIO(fq), BytesIO(fa)))
    with raises(FileFormatError, match="same format"):
        list(read_paired_chunks(BytesIO(fa), BytesIO(fq)))


def test_paired_chunks_one_empty_file():
    fq = b"@r1\nACGT\n+\nIIII\n"
    with raises(FileFormatError, match="File with R1 reads is empty"):
        list(read_paired_chunks(BytesIO(b""), BytesIO(fq)))
    with raises(FileFormatError, match="File with R2 reads is empty"):
        list(read_paired_chunks(BytesIO(fq), BytesIO(b"")))


def test_paired_chunks_short_readinto():
    from io import BufferedIOBase

    class ShortReader(BufferedIOBase):
        def __init__(self, data: bytes, step: int):
            self._data = data
            self._pos = 0
            self._step = step

        def readinto(self, b):
            n = min(len(b), self._step, len(self._data) - self._pos)
            b[:n] = self._data[self._pos : self._pos + n]
            self._pos += n
            return n

    r1 = b"@r1/1\nACGTACGT\n+\nIIIIIIII\n@r2/1\nTGCATGCA\n+\nHHHHHHHH\n"
    r2 = b"@r1/2\nGGGGCCCC\n+\nIIIIIIII\n@r2/2\nAAAATTTT\n+\nHHHHHHHH\n"
    chunks = [
        (c1.tobytes(), c2.tobytes())
        for c1, c2 in read_paired_chunks(
            ShortReader(r1, 5), ShortReader(r2, 7), buffer_size=128
        )
    ]
    assert all(c1 and c2 for c1, c2 in chunks)
    assert b"".join(c1 for c1, _ in chunks) == r1
    assert b"".join(c2 for _, c2 in chunks) == r2


def test_paired_chunks_different_number_of_records():
    record = b"@r\nAA\n+\n##\n"
    buf1 = record
    buf2 = record * 3
    it = read_paired_chunks(BytesIO(buf1), BytesIO(buf2), 16)
    assert next(it) == (record, record)
    with raises(FileFormatError) as error:
        next(it)
    error.match("more data found in the other file")


def test_read_chunks():
    for data in [b"@r1\nACG\n+\nHHH\n", b">r1\nACGACGACG\n"]:
        assert [m.tobytes() for m in read_chunks(BytesIO(data))] == [data]

        # Buffer too small
        with raises(OverflowError):
            list(read_chunks(BytesIO(data), buffer_size=4))


def test_read_chunks_empty():
    assert list(read_chunks(BytesIO(b""))) == []


def test_invalid_file_format():
    with raises(UnknownFileFormat):
        list(read_chunks(BytesIO(b"invalid format")))


def test_read_chunks_bam():
    with gzip.open("tests/data/simple.unaligned.bam", "rb") as f:
        for i, chunk in enumerate(read_chunks(f, 70)):
            if i == 0:
                assert b"Myheader" in chunk.tobytes()
            if i == 1:
                assert b"AnotherHeader" in chunk.tobytes()
            if i == 2:
                assert b"YetAnotherHeader" in chunk.tobytes()
            assert b"RGZA\x00" in chunk.tobytes()
