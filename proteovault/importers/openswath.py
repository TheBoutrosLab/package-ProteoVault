"""Import published OpenSWATH quantities without collapsing fractions."""

import csv

from proteovault.importers.base import BaseImporter


class OpenSWATHImporter(BaseImporter):
    """Import OpenSWATH matrices and the fraction-specific feature report."""

    MATRIX_METHOD = "OpenSWATH"
    PRECURSOR_METHODS = ("Precursor.Quantity", "Precursor.Normalised")
    PROTEIN_METHODS = ("PG.Quantity", "PG.Normalised", "PG.MaxLFQ")

    def import_data(self) -> dict[str, int]:
        self.counts = {"input_rows": 0, "protein_quant": 0, "precursor_quant": 0}
        self.groups = {}
        self.precursors = {}
        self.mappings = set()
        with self.path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames or []
            if len(fields) != len(set(fields)):
                raise ValueError(f"Duplicate OpenSWATH columns: {self.path}")
            if self.path.name.endswith(".pg_matrix.tsv"):
                kind = "protein_matrix"
                required = {"Protein.Group", "Protein.Ids"}
            elif self.path.name.endswith(".pr_matrix.tsv"):
                kind = "precursor_matrix"
                required = {"Protein.Group", "Protein.Ids", "Modified.Sequence",
                            "Stripped.Sequence", "Precursor.Id", "Precursor.Charge",
                            "Fraction.ID"}
            else:
                kind = "report"
                required = {"Run", "Protein.Group", "Protein.Ids",
                            "Modified.Sequence", "Stripped.Sequence", "Precursor.Id",
                            "Precursor.Charge", "Fraction.ID", "Precursor.Quantity"}
            missing = required - set(fields)
            if missing:
                raise ValueError(f"Missing OpenSWATH columns in {self.path}: {sorted(missing)}")
            is_matrix = kind != "report"
            sample_columns = [field for field in fields if field not in required]
            if is_matrix:
                # Matrix identifier columns are fixed by the published contract.
                if not sample_columns:
                    raise ValueError(f"No sample columns in {self.path}")
                channels = {name: self.database.channel(name) for name in sample_columns}
                table = "protein_quant" if kind == "protein_matrix" else "precursor_quant"
                self.database.register_quant_method(self.source_id, table, self.MATRIX_METHOD)
            else:
                channels = {}
                for method in self.PRECURSOR_METHODS:
                    if method in fields:
                        self.database.register_quant_method(self.source_id, "precursor_quant", method)
                for method in self.PROTEIN_METHODS:
                    if method in fields:
                        self.database.register_quant_method(self.source_id, "protein_quant", method)
            seen = set()
            protein_values = {}
            for line, row in enumerate(reader, 2):
                self.counts["input_rows"] += 1
                group_text = row["Protein.Group"]
                group = self.group(group_text, row["Protein.Ids"]) if group_text else None
                if kind == "protein_matrix":
                    if group is None:
                        continue
                    if group_text in seen:
                        raise ValueError(f"{self.path}:{line}: repeated protein group")
                    seen.add(group_text)
                    for name, channel in channels.items():
                        self.add_protein(group, channel, self.MATRIX_METHOD,
                                         self.number(row[name]))
                else:
                    precursor = self.precursor(row)
                    fraction = row["Fraction.ID"]
                    source_precursor = row["Precursor.Id"]
                    if not source_precursor:
                        raise ValueError(f"{self.path}:{line}: empty Precursor.Id")
                    if kind == "precursor_matrix":
                        key = (fraction, source_precursor)
                        if key in seen:
                            raise ValueError(f"{self.path}:{line}: repeated fraction/precursor")
                        seen.add(key)
                        for name, channel in channels.items():
                            value = self.number(row[name])
                            self.add_precursor(precursor, channel, fraction,
                                               source_precursor, self.MATRIX_METHOD, value)
                            if value is not None and group is not None:
                                self.map_precursor(precursor, group)
                    else:
                        run = row["Run"]
                        if not run:
                            raise ValueError(f"{self.path}:{line}: empty Run")
                        if run not in channels:
                            channels[run] = self.database.channel(run)
                        channel = channels[run]
                        key = (run, fraction, source_precursor)
                        if key in seen:
                            raise ValueError(f"{self.path}:{line}: repeated Run/Fraction.ID/Precursor.Id")
                        seen.add(key)
                        for method in self.PRECURSOR_METHODS:
                            if method in fields:
                                self.add_precursor(
                                    precursor, channel, fraction, source_precursor,
                                    method, self.number(row[method]),
                                    q_value=self.number(row.get("Q.Value")),
                                    source_element_id=row.get("Feature.ID") or source_precursor,
                                    rt_seconds=self.number(row.get("RT")),
                                    rt_start_seconds=self.number(row.get("RT.Start")),
                                    rt_stop_seconds=self.number(row.get("RT.Stop")),
                                )
                        if group is not None:
                            self.map_precursor(precursor, group)
                            for method in self.PROTEIN_METHODS:
                                if method not in fields:
                                    continue
                                protein_key = (group, channel, method)
                                value = self.number(row[method])
                                previous = protein_values.get(protein_key)
                                if previous is not None and value is not None and previous != value:
                                    raise ValueError(
                                        f"{self.path}:{line}: conflicting {method} "
                                        f"for protein group {group_text!r} and run {run!r}"
                                    )
                                if protein_key not in protein_values or value is not None:
                                    protein_values[protein_key] = value
                if line % 5000 == 0:
                    self.database.flush()
            for (group, channel, method), value in protein_values.items():
                self.add_protein(group, channel, method, value)
                if self.counts["protein_quant"] % 5000 == 0:
                    self.database.flush()
        return self.record_counts()

    def group(self, text, members):
        key = (text, members)
        if key not in self.groups:
            accessions = [part for part in members.split(";") if part]
            if len(self.groups) >= 100000:
                self.groups.clear()
            self.groups[key] = self.database.group(
                self.source_id, text, accessions, "OpenSWATH")
        return self.groups[key]

    def precursor(self, row):
        key = (row["Stripped.Sequence"], row["Modified.Sequence"],
               int(row["Precursor.Charge"]))
        if key not in self.precursors:
            if len(self.precursors) >= 100000:
                self.precursors.clear()
            self.precursors[key] = self.database.precursor(*key, "OpenSWATH")
        return self.precursors[key]

    def map_precursor(self, precursor, group):
        key = (precursor, group)
        if key not in self.mappings:
            self.database.add("precursor_groups", precursor_id=precursor, group_id=group)
            self.mappings.add(key)
            if len(self.mappings) > 100000:
                self.mappings.clear()

    def add_protein(self, group, channel, method, value):
        self.database.add("protein_quant", group_id=group, channel_id=channel,
                          source_id=self.source_id, method=method, quantity=value)
        self.counts["protein_quant"] += 1

    def add_precursor(self, precursor, channel, fraction, source_precursor,
                      method, value, **annotations):
        self.database.add(
            "precursor_quant",
            quant_id=self.database.identity("precursor_quant", self.source_id,
                                            channel, fraction, source_precursor, method),
            precursor_id=precursor, channel_id=channel, source_id=self.source_id,
            method=method, quantity=value, fraction_id=fraction,
            source_element_id=annotations.pop("source_element_id", source_precursor),
            **annotations,
        )
        self.counts["precursor_quant"] += 1
