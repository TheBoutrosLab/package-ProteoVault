"""Cache eviction must keep the entity requested at the size boundary."""

from unittest.mock import Mock

import pytest

from proteovault.importers.openswath import OpenSWATHImporter


@pytest.mark.parametrize("entity", ["group", "precursor"])
def test_cache_eviction_keeps_new_entity(entity):
    database = Mock()
    getattr(database, entity).return_value = 123
    importer = OpenSWATHImporter("report.tsv", database, 1, "quantitation")
    cache = {index: index for index in range(100000)}
    setattr(importer, "groups" if entity == "group" else "precursors", cache)
    args = ("P1", "P1") if entity == "group" else ({
        "Stripped.Sequence": "PEPTIDE",
        "Modified.Sequence": "PEPTIDE",
        "Precursor.Charge": "2",
    },)

    # The next distinct entity crosses the limit and must still be returned.
    assert getattr(importer, entity)(*args) == 123
    assert len(cache) == 1
    # A repeated lookup must use the newly retained entry.
    assert getattr(importer, entity)(*args) == 123
    getattr(database, entity).assert_called_once()
