from conftest import logger

from gplately.tools import read_rotation_file_pandas

logger.info(__name__)


def test_read_rotation_file_pandas(tmp_path):
    # Blank lines, comment-only lines and non-ASCII (UTF-8) comments should not
    # misalign the "comment" column with the rotation rows (or fail to decode).
    rotation_file = tmp_path / "test.rot"
    rotation_file.write_text(
        "! Header comment\n"
        "701 0.0 90.0 0.0 0.0 000 !Africa\n"
        "\n"
        "   ! Indented comment-only line\n"
        "701 10.0 -1.5 -60.2 2.6 000 !AFR-ABS “Müller”\n"
        "201 0.0 90.0 0.0 0.0 701\n"
        "201 20.0 50.0 -30.0 -5.5 701 ! South America\n",
        encoding="utf-8",
    )

    df = read_rotation_file_pandas(str(rotation_file))

    assert df["reconstruction_plate_id"].tolist() == [701, 701, 201, 201]
    assert df["age"].tolist() == [0.0, 10.0, 0.0, 20.0]
    assert df["angle"].tolist() == [0.0, 2.6, 0.0, -5.5]
    assert df["anchor_plate_id"].tolist() == [0, 0, 701, 701]
    assert df["comment"].tolist() == [
        "Africa",
        "AFR-ABS “Müller”",
        "",
        " South America",
    ]


def test_read_rotation_file_pandas_byte_order_mark(tmp_path):
    # A UTF-8 byte-order mark before a comment-only first line should not make
    # that line count as rotation data.
    rotation_file = tmp_path / "test.rot"
    rotation_file.write_bytes(
        b"\xef\xbb\xbf! Header comment\n" b"701 0.0 90.0 0.0 0.0 000 !Africa\n"
    )

    df = read_rotation_file_pandas(str(rotation_file))

    assert df["reconstruction_plate_id"].tolist() == [701]
    assert df["comment"].tolist() == ["Africa"]


def test_read_rotation_file_pandas_invalid_utf8(tmp_path):
    # A non-UTF-8 byte in a comment (eg, cp1252 "ü") should only affect that comment.
    rotation_file = tmp_path / "test.rot"
    rotation_file.write_bytes(
        b"701 0.0 90.0 0.0 0.0 000 !M\xfcller\n"
        b"701 10.0 -1.5 -60.2 2.6 000 !AFR-ABS\n"
    )

    df = read_rotation_file_pandas(str(rotation_file))

    assert df["reconstruction_plate_id"].tolist() == [701, 701]
    assert df["age"].tolist() == [0.0, 10.0]
    assert df["comment"].tolist() == ["M�ller", "AFR-ABS"]
