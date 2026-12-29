#!/usr/bin/env python3
"""Make the two files of data/spf/ from workbooks of the Federal Reserve Bank of Philadelphia.

    python3 data/make_spf_files.py WORKBOOKS [--out FOLDER] [--downloaded YYYY-MM-DD]

WORKBOOKS is the folder with the five workbooks, which you download yourself. Python 3 is all
that is needed: the script uses the standard library only.

  medianLevel.xlsx, medianGrowth.xlsx
      from https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/median-forecasts
  ROUTPUTQvQd.xlsx
      from https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/routput
  pcpiMvMd.xlsx
      from https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/pcpi
  pcpixMvMd.xlsx
      from https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/pcpix

  --out         where to write; files of the same names there are replaced (default: the folder
                spf beside this script)
  --downloaded  the date written into the files (default: the date of the workbooks on disk)

Terms of use (https://www.philadelphiafed.org/about-us/privacy-notice): the content of the
Bank's website "may be used for informational, educational, and research purposes only".
"Some of the content on this website may be copyrighted. Permission to use such copyrighted
material must be obtained from the owner." The terms do not mention redistribution.
"""

import argparse
import datetime
import re
import sys
import xml.etree.ElementTree as ElementTree
import zipfile
from pathlib import Path

NAMESPACE = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RELATION_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

# The first quarter of the file of first releases.
FIRST_YEAR = 1965


class Workbook:
    """The cells of an .xlsx file, which is a zip archive of XML files."""

    def __init__(self, path):
        self.archive = zipfile.ZipFile(path)
        targets = {relation.get("Id"): relation.get("Target")
                   for relation in self.xml("xl/_rels/workbook.xml.rels")}
        self.sheets = {sheet.get("name"): "xl/" + targets[sheet.get(RELATION_ID)].replace("/xl/", "")
                       for sheet in self.xml("xl/workbook.xml").find("m:sheets", NAMESPACE)}
        self.strings = []
        if "xl/sharedStrings.xml" in self.archive.namelist():
            self.strings = [self.text(item) for item in self.xml("xl/sharedStrings.xml")]

    def xml(self, name):
        return ElementTree.fromstring(self.archive.read(name))

    def text(self, element):
        return "".join(part.text or "" for part in element.iter("{%s}t" % NAMESPACE["m"]))

    def rows(self, sheet):
        """The rows of a sheet as lists of strings, with None for an empty cell."""
        rows = []
        for row in self.xml(self.sheets[sheet]).iter("{%s}row" % NAMESPACE["m"]):
            cells = {}
            for cell in row.findall("m:c", NAMESPACE):
                column = 0
                for letter in re.match("[A-Z]+", cell.get("r"))[0]:
                    column = 26 * column + ord(letter) - ord("A") + 1
                value = cell.find("m:v", NAMESPACE)
                if value is None:
                    cells[column - 1] = self.text(cell) or None
                elif cell.get("t") == "s":
                    cells[column - 1] = self.strings[int(value.text)]
                else:
                    cells[column - 1] = value.text
            rows.append([cells.get(i) for i in range(max(cells) + 1)] if cells else [])
        return rows


def number(text):
    return None if text in (None, "", "#N/A") else float(text)


def field(value):
    return "" if value is None else f"{value:.4f}"


def first_day(quarter):
    year, q = quarter
    return f"{year}-{3 * q - 2:02d}-01"


def quarters_before(quarter, n):
    year, q = divmod(4 * quarter[0] + quarter[1] - 1 - n, 4)
    return year, q + 1


def survey_column(workbook, sheet, name):
    """One column of a sheet of median forecasts, by (year, quarter) of the survey."""
    rows = workbook.rows(sheet)
    i = rows[0].index(name)
    return {(int(float(row[0])), int(float(row[1]))): number(row[i])
            for row in rows[1:] if row and row[0]}


def vintages(workbook, sheet):
    """
    A sheet of the real-time data set: by (year, period) of the data, the value in each
    vintage. A period is labelled 1965:Q1 in quarterly and 1965:01 in monthly data.
    """
    rows = [row for row in workbook.rows(sheet) if row]
    width = len(rows[0])
    data = {}
    for row in rows[1:]:
        year, period = row[0].split(":")
        values = (row + [None] * width)[1:width]
        data[int(year), int(period.strip("Q"))] = [number(value) for value in values]
    return data


def in_quarterly_data(data):
    """A function (quarter, vintage) -> value for a sheet of quarterly data."""
    def value(quarter, vintage):
        return data[quarter][vintage] if quarter in data else None
    return value


def quarterly_average(data):
    """A function (quarter, vintage) -> average of the three months, for monthly data."""
    def value(quarter, vintage):
        year, q = quarter
        months = [data[year, m][vintage] if (year, m) in data else None
                  for m in (3 * q - 2, 3 * q - 1, 3 * q)]
        return None if None in months else sum(months) / 3
    return value


def first_release(value, data, quarter, lag, power):
    """
    Growth in percent from `lag` quarters before, raised to `power`, in the first vintage that
    contains `quarter`. None if that is the first vintage of the workbook, because the first
    release cannot then be told from a later one.
    """
    count = len(next(iter(data.values())))
    for vintage in range(count):
        level = value(quarter, vintage)
        if level is None:
            continue
        base = value(quarters_before(quarter, lag), vintage)
        if vintage == 0 or base is None:
            return None
        return 100 * ((level / base) ** power - 1)
    return None


def median_forecasts(folder):
    level = Workbook(folder / "medianLevel.xlsx")
    growth = Workbook(folder / "medianGrowth.xlsx")
    columns = [
        survey_column(growth, "RGDP", "drgdp3"),
        survey_column(level, "CORECPI", "CORECPI3"),
        survey_column(level, "CPI10", "CPI10"),
        survey_column(level, "CPI05YF05", "CPI05YF05"),
    ]
    return [[first_day(survey), *(field(column.get(survey)) for column in columns)]
            for survey in sorted(columns[0])]


def first_releases(folder):
    output = vintages(Workbook(folder / "ROUTPUTQvQd.xlsx"), "ROUTPUT")
    core = vintages(Workbook(folder / "pcpixMvMd.xlsx"), "pcpix")
    prices = vintages(Workbook(folder / "pcpiMvMd.xlsx"), "pcpi")
    last_year = max(year for data in (output, core, prices) for year, _ in data)
    rows = []
    for quarter in ((year, q) for year in range(FIRST_YEAR, last_year + 1) for q in (1, 2, 3, 4)):
        values = [
            first_release(in_quarterly_data(output), output, quarter, lag=1, power=4),
            first_release(quarterly_average(core), core, quarter, lag=1, power=4),
            first_release(quarterly_average(prices), prices, quarter, lag=4, power=1),
        ]
        if any(value is not None for value in values):
            rows.append([first_day(quarter), *map(field, values)])
    return rows


FILES = {
    "spf_median_forecasts.csv": {
        "workbooks": ["medianLevel.xlsx", "medianGrowth.xlsx"],
        "rows": median_forecasts,
        "columns": ["date", "real_gdp_growth_next_quarter", "core_cpi_inflation_next_quarter",
                    "cpi_inflation_10_year", "cpi_inflation_5_year_5_year_forward"],
        "header": """\
Survey of Professional Forecasters, Federal Reserve Bank of Philadelphia: median forecasts
date: first day of the quarter in which the survey was conducted
real_gdp_growth_next_quarter: medianGrowth.xlsx, sheet RGDP, column drgdp3 (real GNP before 1992)
core_cpi_inflation_next_quarter: medianLevel.xlsx, sheet CORECPI, column CORECPI3
cpi_inflation_10_year: medianLevel.xlsx, sheet CPI10, column CPI10
cpi_inflation_5_year_5_year_forward: medianLevel.xlsx, sheet CPI05YF05, column CPI05YF05
Units: percent a year
Source: https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/median-forecasts""",
    },
    "first_release_growth.csv": {
        "workbooks": ["ROUTPUTQvQd.xlsx", "pcpixMvMd.xlsx", "pcpiMvMd.xlsx"],
        "rows": first_releases,
        "columns": ["date", "real_gdp_growth", "core_cpi_inflation", "cpi_inflation_year_on_year"],
        "header": """\
First-release growth rates of US real GDP and consumer prices, computed from the vintages in the
Real-Time Data Set for Macroeconomists, Federal Reserve Bank of Philadelphia
date: first day of the quarter
real_gdp_growth: quarter on quarter, annualised (real GNP before the vintage of 1992Q1); ROUTPUTQvQd.xlsx
core_cpi_inflation: quarterly average of the index, quarter on quarter, annualised; pcpixMvMd.xlsx
cpi_inflation_year_on_year: quarterly average of the index, from the same quarter of the year before; pcpiMvMd.xlsx
Each value uses the first vintage that contains the whole quarter, for both quarters of the ratio.
The CPI for October 2025 was not published, so the rates that need 2025Q4 are missing.
Units: percent a year
Source: https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/real-time-data-set-full-time-series-history""",
    },
}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("workbooks", type=Path, metavar="WORKBOOKS")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "spf")
    parser.add_argument("--downloaded", type=datetime.date.fromisoformat)
    options = parser.parse_args()

    needed = [name for file in FILES.values() for name in file["workbooks"]]
    absent = [name for name in needed if not (options.workbooks / name).is_file()]
    if absent:
        sys.exit(f"Error: {options.workbooks} has no {', '.join(absent)}. See --help.")

    options.out.mkdir(parents=True, exist_ok=True)
    for name, file in FILES.items():
        downloaded = options.downloaded or max(
            datetime.date.fromtimestamp((options.workbooks / workbook).stat().st_mtime)
            for workbook in file["workbooks"])
        lines = [f"# {line}" for line in file["header"].splitlines()]
        lines.append(f"# Downloaded: {downloaded}")
        lines.append(",".join(file["columns"]))
        lines += [",".join(row) for row in file["rows"](options.workbooks)]
        with open(options.out / name, "w", encoding="utf-8", newline="\n") as output:
            output.write("\n".join(lines) + "\n")
        print("Wrote", options.out / name)


if __name__ == "__main__":
    main()
