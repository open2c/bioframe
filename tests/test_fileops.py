import subprocess
import sys
from io import StringIO
from unittest.mock import patch

import pandas as pd
import pytest

import bioframe
from bioframe.io import fileops

is_big_endian = sys.byteorder == "big"


############# tests #####################
def test_read_table():
    d = """chr1\nchr2\nchr2"""
    assert bioframe.read_table(StringIO(d), schema="bed3").shape == (3, 3)

    # raise a value error if any columns are filled with all NA
    with pytest.raises(ValueError):
        bioframe.read_table(StringIO(d), schema="bed3", schema_is_strict=True)

    # fill with nans to appropriate size if schema_is_strict=False (aka the default)
    d = """chr1      5    10
           chr1     10   20
           chr2    30  40"""
    assert bioframe.read_table(StringIO(d), schema="bed3", sep="\\s+").shape == (3, 3)
    assert bioframe.read_table(StringIO(d), schema="bed6", sep="\\s+").shape == (3, 6)
    assert bioframe.read_table(StringIO(d), schema="bed12", sep="\\s+").shape == (3, 12)

    # bedpe has 10 columns
    d = """chr1    5    10  chr2   5   10   interval1  .  +  -
           chr1    10   20  chr1   5   10   interval2  .  +  -
           chr2    30   40  chr2   5   10   interval3  12  +  -
        """
    assert bioframe.read_table(
        StringIO(d), schema="bedpe", sep=r"\s+", schema_is_strict=True
    ).shape == (3, 10)


_SYNTH_BEDGRAPH = pd.DataFrame(
    {"chrom": ["chr1"], "start": [0], "end": [10], "score": [1.0]}
)
_SYNTH_BED3 = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]})


def test_normalize_chromsizes_for_to_bigwig():
    from bioframe.io.fileops import _normalize_chromsizes

    df = pd.DataFrame(
        {
            "chrom": ["chr2L", "chr3L"],
            "length": [100, 200],
            "name": ["a", "b"],
        }
    )
    got = _normalize_chromsizes(df)
    assert got.name == "length"
    assert got.to_dict() == {"chr2L": 100, "chr3L": 200}

    view = pd.DataFrame(
        {"chrom": ["chr2L"], "start": [0], "end": [100], "name": ["seg"]}
    )
    assert _normalize_chromsizes(view).to_dict() == {"chr2L": 100}

    assert _normalize_chromsizes({"chr2L": 100.0}).to_dict() == {"chr2L": 100}

    with pytest.raises(ValueError, match="fractional"):
        _normalize_chromsizes({"chr2L": 100.5})

    with pytest.raises(ValueError, match="RangeIndex"):
        _normalize_chromsizes(pd.Series([100, 200]))

    with pytest.raises(ValueError, match="integer chromosome lengths"):
        _normalize_chromsizes(pd.Series(["chr2L", "chr3L"], index=[100, 200]))


@pytest.mark.parametrize(
    "writer,track",
    [
        (bioframe.to_bigwig, _SYNTH_BEDGRAPH),
        (bioframe.to_bigbed, _SYNTH_BED3),
    ],
)
@pytest.mark.parametrize(
    "chromsizes",
    [
        {"chr1": 100},
        pytest.param(pd.Series({"chr1": 100}), id="series"),
        pytest.param(
            pd.DataFrame({"chrom": ["chr1"], "length": [100]}), id="chrom_length_df"
        ),
        pytest.param(
            pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [100]}),
            id="viewframe_df",
        ),
    ],
)
def test_writers_accept_valid_chromsizes(writer, track, chromsizes, tmp_path):
    if writer is bioframe.to_bigwig:
        binary_name = "bedGraphToBigWig"
        chromsizes_arg_index = 2
    else:
        binary_name = "bedToBigBed"
        chromsizes_arg_index = 3

    captured = []

    def fake_run(cmd_argv, **kwargs):
        with open(cmd_argv[chromsizes_arg_index], encoding="utf-8") as handle:
            captured.append(handle.read())
        return subprocess.CompletedProcess(cmd_argv, 0, b"", b"")

    with patch.object(fileops, "_find_ucsc_binary", return_value=binary_name), patch(
        "bioframe.io.fileops.subprocess.run", fake_run
    ):
        result = writer(track, chromsizes, str(tmp_path / "out"))

    assert captured == ["chr1\t100\n"]
    assert result.returncode == 0


@pytest.mark.parametrize(
    "writer,track",
    [
        (bioframe.to_bigwig, _SYNTH_BEDGRAPH),
        (bioframe.to_bigbed, _SYNTH_BED3),
    ],
)
def test_writers_reject_fractional_chromsizes(writer, track, tmp_path):
    with pytest.raises(ValueError, match="fractional"):
        writer(track, {"chr1": 100.5}, str(tmp_path / "out"))


@pytest.mark.parametrize(
    "writer,track",
    [
        (bioframe.to_bigwig, _SYNTH_BEDGRAPH),
        (bioframe.to_bigbed, _SYNTH_BED3),
    ],
)
def test_writers_reject_viewframe_with_nonzero_start(writer, track, tmp_path):
    view = pd.DataFrame({"chrom": ["chr1"], "start": [1], "end": [100]})
    with pytest.raises(ValueError, match="start=0"):
        writer(track, view, str(tmp_path / "out"))


@pytest.mark.parametrize(
    "writer,track",
    [
        (bioframe.to_bigwig, _SYNTH_BEDGRAPH),
        (bioframe.to_bigbed, _SYNTH_BED3),
    ],
)
def test_writers_reject_invalid_chromsizes_dataframe(writer, track, tmp_path):
    bad = pd.DataFrame({"chrom": ["chr1"], "foo": [100]})
    with pytest.raises(ValueError, match="chromsizes DataFrame"):
        writer(track, bad, str(tmp_path / "out"))


def test_read_chromsizes():
    d = """chr1\nchr2\nchr2"""
    with pytest.raises(ValueError):
        bioframe.read_chromsizes(StringIO(d))

    d = """chr1\t1\nchr3\t2\nchr2\t3\n """
    chromsizes = bioframe.read_chromsizes(StringIO(d))
    assert isinstance(chromsizes, pd.Series)
    assert chromsizes.name == "length"
    assert list(chromsizes.index) == ["chr1", "chr2", "chr3"]
    assert list(chromsizes.values) == [1, 3, 2]


def test_read_beds():
    # Checking that we properly read common bed schemas
    schemas = ["narrowPeak", "jaspar", "bed9", "bed12"]

    for schema in schemas:
        _ = bioframe.read_table(
            f"tests/test_data/{schema}.bed", schema=schema, schema_is_strict=True
        )


@pytest.mark.skipif(is_big_endian, reason="Test skipped on big-endian systems")
def test_read_sam():
    pytest.importorskip("pysam")
    # SAM file taken from https://github.com/samtools/samtools/blob/develop/examples/toy.sam
    _ = bioframe.read_alignments("tests/test_data/toy.sam")


@pytest.mark.skipif(is_big_endian, reason="Test skipped on big-endian systems")
def test_read_bam():
    pytest.importorskip("pysam")
    # converted toy.sam via `samtools view -bS toy.sam > toy.bam;
    # index file created with `samtools index toy.bam`
    _ = bioframe.read_alignments("tests/test_data/toy.bam")
