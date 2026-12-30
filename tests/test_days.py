"""The first and last day of a file with measured series."""

import gzip

import pytest

from rffm_data_pipeline.forcing.days import covered_days
from rffm_data_pipeline.forcing.steps import Steps


@pytest.mark.parametrize(
    ("text", "options", "days"),
    [
        # Dates name their day; rows without a value do not count.
        ("date,a,b\n2001-01-01,,\n2001-01-02,NA,1\n2001-01-03,2,\n2001-01-04,-999,\n", {},
         ("2001-01-02", "2001-01-03")),
        # A row per station and time, in any order.
        ("station,time,value\nb,2001-01-05,1\nb,2001-01-06,1\na,2001-01-02,1\na,2001-01-03,1\n",
         {}, ("2001-01-02", "2001-01-06")),
        ("year month date hour v1\n2001 1 1 0 3\n2001 1 2 0 3\n", {}, ("2001-01-01", "2001-01-02")),
        ("day;x\n01/02/2001;1\n02/02/2001;1\n", {"time_column": "day", "time_format": "%d/%m/%Y"},
         ("2001-02-01", "2001-02-02")),
        # Half days at both ends are left out.
        ("time,q\n" + "".join(f"2001-01-0{d} {h:02d}:00,1\n" for d in (1, 2, 3) for h in range(24)
                               if (d, h) > (1, 6) and (d, h) < (3, 18)),
         {}, ("2001-01-02", "2001-01-02")),
        ("id,x,y\n1,5,6\n", {}, None),
        ("time,q\nyesterday,1\n", {}, None),
        ("", {}, None),
    ],
)  # fmt: skip
def test_covered_days(tmp_path, text, options, days):
    path = tmp_path / "a.csv"
    path.write_text(text)
    assert covered_days(path, **options) == days
    packed = tmp_path / "a.csv.gz"
    packed.write_bytes(gzip.compress(text.encode()))
    assert covered_days(packed, **options) == days


def test_hourly_values_are_stamped_at_their_end(tmp_path):
    path = tmp_path / "a.csv"
    hours = [f"2001-01-01 {h:02d}:00,1" for h in range(1, 24)] + ["2001-01-02 00:00,1"]
    path.write_text("\n".join(["time,p", *hours]))
    assert covered_days(path) == ("2001-01-01", "2001-01-01")
    assert covered_days(path, timestamp="start") is None
    assert covered_days(tmp_path / "gone.csv") is None


def test_a_last_day_without_a_time_is_whole():
    assert Steps.between("2001-01-01", "2001-01-02", 1).n == 48
    assert Steps.between("2001-01-01", "2001-01-02", 6).n == 8
    assert Steps.between("2001-01-01", "2001-01-02T00:00", 1).n == 25
    assert Steps.between("2001-01-01", "2001-01-03", 48).n == 2
