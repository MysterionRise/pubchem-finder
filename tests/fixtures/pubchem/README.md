# PubChem assay outcome fixture

`diazepam-assay-outcomes.json.gz` retains every AID/outcome row, including
repeated rows, from the public [CID 3016 assay summary](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/3016/assaysummary/JSON)
retrieved on 2026-12-13. The other columns were removed; row order is unchanged.
It contains 5,448 rows for 2,686 distinct assays.

At retrieval, the independent PUG REST [active AID list](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/3016/aids/JSON?aids_type=active)
contained 279 AIDs and the [inactive list](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/3016/aids/JSON?aids_type=inactive)
contained 790. The recorded fixture is for offline regression tests; these counts
are a snapshot, not a claim about future PubChem data.
