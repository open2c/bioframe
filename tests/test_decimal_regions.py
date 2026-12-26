from bioframe.core.stringops import parse_region_string


def test_decimal_regions():
    assert parse_region_string("chr1:4.1Mb-5Mb") == ("chr1", 4100000, 5000000)
