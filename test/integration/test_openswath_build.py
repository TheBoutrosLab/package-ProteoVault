"""Published OpenSWATH outputs preserve each fraction's measurements."""

import csv

import duckdb
import pytest

from proteovault import VaultBuilder, VaultValidator
from proteovault.cli.main import main


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def open_swath_output(pipeline, fractions):
    old = next(pipeline.rglob("DIA-NN"))
    target = old.with_name("OpenSWATH")
    old.rename(target)
    for path in target.iterdir():
        path.unlink()
    report = []
    matrix = []
    for fraction in fractions:
        matrix.append({
            "Protein.Group": "P1;P2", "Protein.Ids": "P1;P2",
            "Modified.Sequence": "PEPTIDE", "Stripped.Sequence": "PEPTIDE",
            "Precursor.Id": "PEPTIDE/2", "Precursor.Charge": "2",
            "Fraction.ID": fraction, "S1": "20", "S2": "30",
        })
        for sample, value in (("S1", 20), ("S2", 30)):
            report.append({
                "Run": sample, "Protein.Group": "P1;P2", "Protein.Ids": "P1;P2",
                "Modified.Sequence": "PEPTIDE", "Stripped.Sequence": "PEPTIDE",
                "Precursor.Id": "PEPTIDE/2", "Precursor.Charge": "2",
                "Fraction.ID": fraction, "Precursor.Quantity": str(value),
                "Precursor.Normalised": str(value + 1), "PG.Quantity": "100",
                "PG.Normalised": "110", "PG.MaxLFQ": "120", "Q.Value": "0.01",
                "RT": "100", "RT.Start": "90", "RT.Stop": "110",
                "Feature.ID": f"{sample}-{fraction}",
            })
    # Unassigned precursor remains quantifiable without a fabricated protein group.
    report.append({
        "Run": "S1", "Protein.Group": "", "Protein.Ids": "",
        "Modified.Sequence": "UNASSIGNED", "Stripped.Sequence": "UNASSIGNED",
        "Precursor.Id": "UNASSIGNED/2", "Precursor.Charge": "2",
        "Fraction.ID": fractions[0], "Precursor.Quantity": "7",
    })
    write_tsv(target / "TEST-report.pg_matrix.tsv",
              ["Protein.Group", "Protein.Ids", "S1", "S2"],
              [{"Protein.Group": "P1;P2", "Protein.Ids": "P1;P2",
                "S1": "120", "S2": "120"}])
    write_tsv(target / "TEST-report.pr_matrix.tsv", list(matrix[0]), matrix)
    write_tsv(target / "TEST-report.tsv", list(report[0]), report)
    return target


@pytest.mark.parametrize("fractions", [("F1",), ("F1", "F2")])
def test_build_and_validate_openswath(pipeline, tmp_path, fractions):
    open_swath_output(pipeline, fractions)
    output = tmp_path / "openswath.duckdb"
    assert main(["build", "--pipeline-output", str(pipeline),
                 "--output", str(output)]) == 0
    assert main(["validate", str(output)]) == 0
    assert VaultValidator(output).validate()["valid"]
    with duckdb.connect(str(output), read_only=True) as connection:
        assert connection.execute(
            "SELECT count(*) FROM precursor_quant_long WHERE method='Precursor.Quantity'"
        ).fetchone()[0] == len(fractions) * 2 + 1
        assert connection.execute(
            "SELECT count(DISTINCT fraction_id) FROM precursor_quant_long "
            "WHERE method='Precursor.Quantity'"
        ).fetchone()[0] == len(fractions)
        assert connection.execute(
            "SELECT count(*) FROM protein_quant_long "
            "WHERE quantification_method='PG.MaxLFQ'"
        ).fetchone()[0] == 2
        assert connection.execute(
            "SELECT count(*) FROM protein_quant_long "
            "WHERE quantification_method='OpenSWATH'"
        ).fetchone()[0] == 2
        assert connection.execute(
            "SELECT count(*) FROM precursor_quant_long "
            "WHERE method='Precursor.Quantity' AND quantity=7"
        ).fetchone()[0] == 1


def test_reject_duplicate_sample_fraction_precursor(pipeline, tmp_path):
    target = open_swath_output(pipeline, ("F1", "F2"))
    report = target / "TEST-report.tsv"
    with report.open("a") as handle:
        handle.write(report.read_text().splitlines()[1] + "\n")
    with pytest.raises(ValueError, match="repeated Run/Fraction.ID/Precursor.Id"):
        VaultBuilder(pipeline, tmp_path / "duplicate.duckdb").build()


def test_existing_diann_build_still_valid(pipeline, tmp_path):
    assert VaultBuilder(pipeline, tmp_path / "diann.duckdb").build()["validation"]["valid"]
