"""Pydantic models shared by the CLI and the MCP server."""

from typing import Annotated, Self

from pydantic import BaseModel, Field, PlainSerializer, model_validator

PUBCHEM_COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"


class CompoundRecord(BaseModel):
    """One PubChem compound as returned by the PUG REST property table."""

    cid: int = Field(description="PubChem Compound ID")
    title: str | None = Field(None, description="PubChem title (common name)")
    iupac_name: str | None = None
    smiles: str | None = Field(None, description="SMILES with stereo and isotopes")
    connectivity_smiles: str | None = Field(
        None, description="SMILES without stereo/isotopes"
    )
    inchikey: str | None = None
    molecular_formula: str | None = None
    molecular_weight: float | None = None
    xlogp: float | None = None
    h_bond_donors: int | None = None
    h_bond_acceptors: int | None = None
    tpsa: float | None = None

    pubchem_url: str = Field(default="", json_schema_extra={"readOnly": True})

    @model_validator(mode="after")
    def populate_pubchem_url(self) -> Self:
        self.pubchem_url = PUBCHEM_COMPOUND_URL.format(cid=self.cid)
        return self


class LookupResult(BaseModel):
    """Result of a PubChem lookup."""

    query: str
    by: str
    compounds: list[CompoundRecord]


def _round_descriptor(value: float) -> float:
    return round(value, 3)


Descriptor = Annotated[float, PlainSerializer(_round_descriptor)]


class Properties(BaseModel):
    """RDKit descriptors for one structure."""

    input_smiles: str
    canonical_smiles: str
    molecular_formula: str
    molecular_weight: Descriptor
    logp: Descriptor
    num_h_donors: int
    num_h_acceptors: int
    tpsa: Descriptor
    num_rotatable_bonds: int
    num_aromatic_rings: int
    num_heavy_atoms: int
    lipinski_ok: bool = Field(description="Passes Lipinski's Rule of Five")


class Standardized(BaseModel):
    """Result of standardizing a structure."""

    input_smiles: str
    smiles: str = Field(description="Canonical SMILES of the standardized parent")
    changed: bool = Field(description="Whether standardization altered the structure")
    removed: list[str] = Field(
        default_factory=list,
        description="What was left out of the parent, as SMILES: counter-ions and "
        "solvents, but also the smaller component of a mixture or a metal. Tell the "
        "user when it is more than a counter-ion",
    )
    note: str | None = Field(
        default=None,
        description="Set when the input was returned as given (a metal compound, "
        "or nothing organic), or when what was left out may matter: a metal, or an "
        "organic component that is not a common counter-ion or solvent. Tell the user",
    )


class Comparison(BaseModel):
    """Fingerprint similarity between two structures."""

    smiles_a: str
    smiles_b: str
    ecfp4_tanimoto: float = Field(
        description="Tanimoto on Morgan r=2, 2048 bits. Search scores use 1024 bits "
        "by default and can differ for the same pair; local search uses the "
        "index's fingerprint settings"
    )
    maccs_tanimoto: float = Field(description="Tanimoto on MACCS keys")


class IndexedCompound(BaseModel):
    """One compound from the local index."""

    cid: int
    smiles: str | None = None
    inchikey: str | None = None
    iupac_name: str | None = None
    molecular_formula: str | None = None
    molecular_weight: float | None = None

    pubchem_url: str = Field(default="", json_schema_extra={"readOnly": True})

    @model_validator(mode="after")
    def populate_pubchem_url(self) -> Self:
        self.pubchem_url = PUBCHEM_COMPOUND_URL.format(cid=self.cid)
        return self


class SimilarityHit(IndexedCompound):
    """A compound from a local similarity search."""

    similarity: float = Field(description="Similarity to the query, 0 to 1")


class SimilarityResults(BaseModel):
    """Result of a similarity search over the local index."""

    query_smiles: str
    threshold: float
    metric: str
    fingerprint: str = Field(description="Fingerprint the index was built with")
    n_indexed: int = Field(description="Compounds in the index")
    search_scope: str = Field(
        default="index",
        description="'index': the local index built with `index build`; 'demo': the "
        "built-in demo set of FDA-approved drugs, searched while no index is built",
    )
    truncated: bool = Field(
        default=False,
        description="True when more compounds reach the threshold than top_k: hits "
        "and scaffolds then hold only the best top_k, so their counts are not "
        "totals. Raise top_k (up to 1000) to see more, or the threshold for a "
        "list that is complete",
    )
    note: str | None = Field(
        default=None,
        description="Caveats in a sentence each: that the demo set was searched, "
        "that the list was cut at top_k; tell the user",
    )
    hint: str | None = Field(
        default=None,
        description="How to search all of PubChem or build a local index when "
        "the demo set was searched",
    )
    hits: list[SimilarityHit]
    scaffolds: list["ScaffoldGroup"] | None = Field(
        default=None,
        description="The hits returned, grouped by Murcko scaffold, when requested",
    )
    warning: str | None = Field(
        default=None,
        description="Set when the results may be wrong or incomplete (files of the "
        "index changed after it was merged, or chunks were fingerprinted before "
        "2.2.4 from the SDF's mol block); tell the user",
    )


class SubstructureResults(BaseModel):
    """Result of a substructure search over the local index."""

    query: str
    query_type: str = Field(description="'smiles' or 'smarts'")
    n_indexed: int = Field(description="Compounds in the substructure index")
    search_scope: str = Field(
        default="index",
        description="'index': the local index built with `index build`; 'demo': the "
        "built-in demo set of FDA-approved drugs, searched while no index is built",
    )
    note: str | None = Field(
        default=None,
        description="A one-sentence caveat about the demo set searched; tell the user",
    )
    hint: str | None = Field(
        default=None,
        description="How to search all of PubChem or build a local index when "
        "the demo set was searched",
    )
    n_candidates: int = Field(
        description="Compounds that passed the fingerprint screen: an upper bound on matches"
    )
    n_checked: int = Field(description="Candidates verified atom by atom")
    exhaustive: bool = Field(
        description="True if every candidate was checked, so the hits are all the matches"
    )
    hits: list[IndexedCompound] = Field(description="Matches, lowest CID first")
    warning: str | None = Field(
        default=None,
        description="Set when matches may be missing (files of the index changed "
        "after it was merged, or RDKit changed since it was built); tell the user",
    )


class IndexStatus(BaseModel):
    """State of the local index."""

    state: str = Field(
        description="'ready' or 'not_built'. A ready index with unmerged_chunks "
        "needs `index build` to finish; see hint"
    )
    home: str = Field(description="Data directory")
    n_compounds: int = 0
    n_failed: int = 0
    fingerprint: str | None = None
    built_at: str | None = None
    size_bytes: int = 0
    memory_bytes: int = Field(default=0, description="RAM needed to search in memory")
    chunks_in_index: int = 0
    chunks_built: int = Field(default=0, description="Chunks on disk, merged or not")
    unmerged_chunks: list[str] = Field(
        default_factory=list,
        description="Chunks whose file was indexed again after the index was merged "
        "(a build failed, was stopped, or is running): until a build completes, "
        "searches return their earlier compounds without structures and do not "
        "find compounds added since",
    )
    old_fingerprint_chunks: list[str] = Field(
        default_factory=list,
        description="Chunks fingerprinted by 2.2.3 or earlier from the SDF's mol "
        "block rather than the structure they store, so a compound with an imine or "
        "amidine N-H scores below 1 against its own SMILES: see hint for the build "
        "that fingerprints them again",
    )
    loaded: bool = Field(
        default=False, description="Whether this process has the index in use"
    )
    mode: str | None = Field(default=None, description="'memory' or 'disk' once loaded")
    substructure: bool = Field(
        default=False, description="Whether substructure search is available"
    )
    substructure_size_bytes: int = 0
    substructure_memory_bytes: int = Field(
        default=0, description="RAM needed to screen substructures in memory"
    )
    search_scope: str = Field(
        default="none",
        description="What similarity_search and substructure_search search now: "
        "'index' (this index), 'demo' (the built-in demo set of FDA-approved drugs, "
        "built on first use) or 'none'",
    )
    demo_compounds: int = Field(
        default=0,
        description="Compounds in the built-in demo set (0 when PUBCHEM_FINDER_DEMO=0)",
    )
    hint: str | None = None


# --------------------------------------------------------------------------- #
# PubChem knowledge tools
# --------------------------------------------------------------------------- #


class RemoteHit(CompoundRecord):
    """A compound found by one of PubChem's structure searches."""

    ecfp4_similarity: float | None = Field(
        default=None,
        description=(
            "Tanimoto similarity to the query on ECFP4 (Morgan radius 2, 1024 bits, "
            "the local index default), computed locally; comparable with the local "
            "similarity_search"
        ),
    )


class RemoteSearchResults(BaseModel):
    """Result of a PubChem structure search over all of PubChem."""

    query_smiles: str
    search: str = Field(description="'similarity', 'substructure' or 'identity'")
    threshold: int | None = Field(
        default=None, description="PubChem similarity threshold, 0-100"
    )
    max_records: int
    truncated: bool = Field(
        description="Identity matches were omitted, or another search reached its limit"
    )
    hits: list[RemoteHit]
    note: str


class Synonyms(BaseModel):
    """Names PubChem knows a compound by, most common first."""

    cid: int
    synonyms: list[str]
    cas_numbers: list[str] = Field(
        description="CAS Registry Numbers with a valid check digit"
    )
    total: int = Field(description="Synonyms PubChem has before the limit was applied")


class CrossRefs(BaseModel):
    """External identifiers linked to a compound."""

    cid: int
    counts: dict[str, int] = Field(description="Number of identifiers of each type")
    samples: dict[str, list[str]] = Field(
        description="First few identifiers of each type"
    )
    pubmed_urls: list[str] = Field(default_factory=list)
    unavailable: list[str] = Field(
        default_factory=list,
        description="Identifier types PubChem did not return in time; they are left out "
        "of counts and samples, so their number is unknown, not zero",
    )
    note: str | None = Field(
        default=None, description="Why some types are missing; tell the user"
    )


class SourcedText(BaseModel):
    text: str
    source: str | None = None
    url: str | None = None


class Description(BaseModel):
    """Short curated descriptions of a compound."""

    cid: int
    title: str | None
    descriptions: list[SourcedText]


class TargetActivity(BaseModel):
    """One target: the gene IDs and protein accessions that PubChem's table lists
    together, or a protein accession it lists with no gene."""

    target_accession: str | None = Field(
        description="A protein accession of the target (UniProt's when PubChem has one)"
    )
    target_gene_id: str | None = Field(
        description="NCBI Gene ID (the one most rows name when PubChem lists the "
        "protein under several); None when PubChem names no gene for the accession"
    )
    active_assays: int = Field(description="Distinct assays with an active result")


class PotentResult(BaseModel):
    aid: int
    assay_name: str | None
    activity_name: str | None = Field(description="What was measured, e.g. IC50, Ki")
    value_um: float
    target_accession: str | None
    target_gene_id: str | None = None


class BioactivitySummary(BaseModel):
    """Aggregate of PubChem's bioassay results for one compound."""

    cid: int
    tested: bool
    n_assays: int = Field(description="Distinct BioAssay AIDs")
    outcomes: dict[str, int] = Field(
        description="Distinct assay (AID) counts by outcome. An assay can report "
        "different outcomes for different substances, so these counts can sum "
        "to more than n_assays"
    )
    top_targets: list[TargetActivity] = Field(
        description="Targets with the most active assays, one row per gene. "
        "Accessions and gene IDs that PubChem's table lists together are one "
        "target; a protein listed with no gene is a target by its accession"
    )
    most_potent: list[PotentResult] = Field(
        description="Active results with the lowest potency-type values in µM (IC50, "
        "EC50, AC50, Potency, Ki, Kd, ID50, ED50, MIC, GI50). Other measurements "
        "(Vmax, Km, plasma levels, solubility) and unnamed values are left out. One "
        "entry per assay and value: when PubChem lists a result under several "
        "proteins (the subunits of one receptor), the first is named. The lowest "
        "value is not always the most meaningful: check the assay"
    )

    pubchem_url: str = Field(default="", json_schema_extra={"readOnly": True})

    @model_validator(mode="after")
    def populate_pubchem_url(self) -> Self:
        self.pubchem_url = (
            PUBCHEM_COMPOUND_URL.format(cid=self.cid) + "#section=BioAssay-Results"
        )
        return self


class Annotation(BaseModel):
    section: str = Field(
        description="Section path, e.g. 'Hazards Identification > GHS Classification'"
    )
    name: str | None = None
    text: str
    source: str | None = None
    url: str | None = None
    license: str | None = None
    references: list[str] = Field(
        default_factory=list,
        description="Primary references for this value, as PubChem gives them "
        "(e.g. a citation or 'PMID:...'). Empty when PubChem gives none",
    )


class AnnotationSection(BaseModel):
    """Curated annotations from a PubChem compound page section."""

    cid: int
    title: str | None
    heading: str
    annotations: list[Annotation]
    n_total: int = Field(description="Annotations available before trimming")
    truncated: bool
    sources: list[str] = Field(description="Depositors of the annotations shown")
    unread: list[str] = Field(
        default_factory=list,
        description="Entries PubChem has in this section that cannot be shown yet "
        "(external tables, images), by section path, with row counts where PubChem "
        "gives them. Read them on the compound's PubChem page",
    )


# --------------------------------------------------------------------------- #
# Assistant features
# --------------------------------------------------------------------------- #


class StructuralAlert(BaseModel):
    """A substructure flagged by a published filter set."""

    catalog: str = Field(description="Filter set, e.g. PAINS_A, Brenk, NIH")
    name: str = Field(description="Alert name, e.g. ene_rhod_A(235)")
    atoms: list[int] = Field(
        description="Indices of the matched atoms in the input SMILES"
    )
    reference: str | None = Field(
        default=None, description="Publication defining the filter"
    )


class MedchemProfile(BaseModel):
    """Drug-likeness and liability triage for one structure."""

    input_smiles: str
    canonical_smiles: str
    qed: float = Field(
        description="Quantitative estimate of drug-likeness, 0 (poor) to 1, of the "
        "structure without isotope labels"
    )
    sa_score: float | None = Field(
        default=None,
        description="Synthetic accessibility, 1 (easy) to 10 (very hard), of the "
        "structure without isotope labels; None if unavailable",
    )
    molecular_weight: Descriptor
    logp: Descriptor
    num_h_donors: int
    num_h_acceptors: int
    tpsa: Descriptor
    num_rotatable_bonds: int
    lipinski_violations: list[str] = Field(description="Broken Rule-of-Five criteria")
    veber_ok: bool = Field(description="Rotatable bonds <= 10 and TPSA <= 140")
    alerts: list[StructuralAlert]
    pains_free: bool = Field(description="No PAINS alert matched")
    murcko_scaffold: str = Field(
        description="Bemis-Murcko scaffold SMILES; empty if acyclic"
    )


class ScaffoldGroup(BaseModel):
    """Hits that share a Bemis-Murcko scaffold."""

    scaffold: str = Field(description="Scaffold SMILES; empty for acyclic compounds")
    cids: list[int]
    best_similarity: float
