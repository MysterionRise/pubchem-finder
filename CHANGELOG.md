# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [2.2.4] - 2026-12-29

### Added

- `examples/openai_agents.py`: an OpenAI Agents SDK agent with pubchem-finder's tools over MCP (#106).
- `compound_properties` and `props` include the molecular formula (#162).
- Add `pubchem exact --max` and `max_records` for `pubchem_exact_match` (1 to 200, default 25). The result limit can now be raised when the search reaches it (#162).
- `examples/langgraph_client.py`: a LangGraph agent with pubchem-finder's tools over MCP (#34).

### Changed

- `pubchem similarity` and `pubchem_similarity_search` rank PubChem's candidates by ECFP4 before cutting to `max_records`, instead of re-sorting the first N PubChem listed (#155). Each query now asks PubChem for up to 200 candidates, a larger request than before, even with a small `--max`. `truncated` in JSON output now means the 200-candidate cap was reached, not that `max_records` was; a consumer that treated `truncated` as "raise max" should read it as "try a higher threshold" instead, and it is false for queries that previously reported true.

- SMILES and SMARTS inputs with a space, tab, line break, or non-ASCII character are refused with an error instead of being cut at that point. Previously `CCO CCN` or `CCO😀` was silently answered as ethanol. Clients that sent a `SMILES name` line or several structures in one string now get an error and should send one structure per call, joining the parts of a mixture with `.` (#212).

- A SMARTS passed where a SMILES belongs is refused when its atoms are written as
  atomic numbers (#212). RDKit reads `[#6]` in a SMILES as a carbon without hydrogens,
  so phenol written `[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1-[#8]` came back with a molecular
  weight of 88.07 instead of 94.11. That covers atoms with an isotope too (`[13#6]`).
  A CXSMILES extension (`C[C@H](N)C(=O)O |&1:1|`) is refused with a message that names
  it: its stereo groups were read and then dropped, so a racemate came back as one
  enantiomer. In a `.smi` batch file, where the extension used to be read as the start
  of the row's id, the row now gets that error.

- Index builds inherit existing fingerprint settings when `--radius` and
  `--fp-size` are omitted. These options are refused with `--demo` or a
  substructure-only build, which previously ignored them (#227).

- Batch commands exit with status 1 when every input row fails, while retaining the error CSV and summary (#216).

- Local index searches report invalid `PUBCHEM_FINDER_INDEX_MODE` values instead of silently choosing `auto` (#228).

- An empty `--home` is refused instead of using the current directory, and commands printed in messages quote the data directory with `shlex.quote` (part of #231).

### Fixed
- The MCP server tells models where a structure comes from, so a named compound is
  looked up instead of recalled (#192). Models passed a SMILES written from memory in 29
  of 37 questions that named a compound; of 38 remembered structures checked against
  PubChem's record, 7 differed (a metformin tautomer that matches nothing in the index,
  dihydromorphine for morphine), so the wrong structure was searched and the answer
  looked right. The instructions now say to call `pubchem_lookup` first and pass on the
  SMILES it returns, and every `smiles`, `smiles_a`, `smiles_b` and `reference_smiles`
  parameter of the nine tools that take one says the same in its schema, where a model
  fills the argument in. Measured: the lookup came first in 20 of 20 runs with the
  sentence, 0 of 20 without. The two substructure tools, whose query is a fragment
  naming a chemical class rather than a compound, say so instead; `substructure_search`'s
  `query` had no description at all.
- `index status` and local similarity results say when the index holds chunks that were
  fingerprinted before the fix below, and `index build` fingerprints such a chunk again
  when it is given its file (#187). The fix reaches a chunk only when it is built again,
  which an upgrade does not do, so an index built by 2.2.3 or earlier went on scoring
  metformin 0.68 against its own SMILES without a word, and the build skipped the chunk
  as unchanged. The manifest now records what each merged chunk was fingerprinted from;
  one that records nothing was merged before the fix. `index status` lists the chunks in
  `old_fingerprint_chunks`. A chunk of PubChem's download records no file, so unless
  `--keep-sdf` kept its SDF the message says a new index is the only way to current
  fingerprints for it. The built-in demo set was never affected and never asks for a
  rebuild.
- A demo index another process has just finished is no longer deleted by a build that
  lost the race to it (part of #112). The process that won then searched an index the
  loser had deleted under it. Only a directory with no manifest, left by a build stopped
  while moving its index into place, is cleared now.
- InChIKey lookups reject an InChI or malformed key before any PubChem request, normalize letter case and an optional `InChIKey=` prefix, and retain 14-letter connectivity-block searches (part of #190).
- MCP output schemas now declare `pubchem_url` for compound records, search
  hits, and bioactivity summaries, matching the fields returned by the tools
  (#233).
- Bioactivity outcomes count each assay once per outcome rather than counting repeated substance/target rows; CLI and tool descriptions state the unit and allow an assay to have several outcomes (#189).
- Retry transient PubChem connection, read and server-protocol failures with the existing attempt budget and backoff, including read-only POST lookups (#199).
- Molecule captions use a readable fixed font, wrap to three lines, and end in an ellipsis when longer, in both grids and similarity maps. The triage prompt asks for short captions and lists alert names in the text (part of #221).
- The `compare` tool description and `ecfp4_tanimoto` field explain that its 2048-bit fingerprint can give a different score from the 1024-bit search default for the same pair. The scores and fingerprint settings are unchanged (#220).
- Relative `--home` and `PUBCHEM_FINDER_HOME` values warn with the resolved data directory. They still resolve against the process working directory; use an absolute path in MCP client configurations (#231).
- `index build` fingerprints the structure it stores and shows (#187). Read from
  PubChem's mol block, a compound with an imine or amidine N-H kept that hydrogen as an
  atom, so 0.8% of PubChem did not match themselves: metformin scored 0.68 against its
  own SMILES, benzamidine 0.67 and guanidine 0.5, and at the default threshold of 0.7
  they were not found at all. Records without a SMILES field no longer store
  `[H]/N=...`, and a SMILES field of more than one word (a wrapped line, a name after
  the SMILES) is not used: RDKit reads only its first word. A chunk built before this
  fix keeps its fingerprints until it is built again; chunks built from now on record
  `fingerprint_of: "smiles"`, so older ones can be told apart.
- Local similarity results say when they were cut at `top_k` (#191). A list of 20 looked
  like the whole answer, so counts were reported as totals: "17 hits in 4 series" where
  44 compounds in 17 series reach the threshold. `similarity_search` returns
  `truncated: true` and a sentence in `note` when more compounds reach the threshold
  than were returned, the `search` command prints "top 20 of more than 20 hit(s)"
  instead of "20 hit(s)", and the `find_analogues` prompt asks for 40 hits and tells
  the model to say when its counts are partial. `search -i` writes the same CSV as
  before and says on standard error which inputs had more hits than `--top`.
- At most eight MCP tool calls to PubChem run at once, so lookups waiting for the rate limit no longer hold every worker thread and delay local tools (#200).
- PubChem's gateway answers 502 and 504 are retried like 429 and 503, with the same
  backoff; they used to fail on the first request. PubChem's own timeout fault is still
  not retried (part of #199).
- `medchem_profile` and `triage` give the synthetic accessibility and QED of the
  structure without its isotope labels, and rotatable bonds are counted the same way
  (#211). DMSO-d6 scored 7.93 where DMSO scores 3.11, [14C]urea 6.4 against 1.93, and
  `CCO[2H]` had one rotatable bond. Molecular weight still includes the labels.
- `index build` can extend an index after an RDKit or FPSim2 upgrade (#214). A chunk
  another version fingerprinted is built again when its `--sdf` file is given and has
  not changed, also when the file has moved, instead of blocking the build; such a file
  is now fingerprinted again even when nothing is being added. A build that leaves
  such a chunk as it is is still refused, and the refusal now names the one build that
  brings every such chunk up to date (`index build --sdf` with all of their files)
  where it used to offer only a new data directory. Where the index cannot name a
  chunk's file (it was moved, removed or renamed, or the chunk records none), the
  command has `--sdf FILE` in its place and the message says which file that has to be.
  A chunk from PubChem's download is fingerprinted again from its SDF where `--keep-sdf`
  kept it; without it the message keeps to the new data directory.
- `pubchem_synonyms` and `pubchem synonyms` return an empty list for an existing
  compound with no synonyms, instead of reporting it as not found (#223).
- Demo similarity and substructure results keep their caveat in a short `note`
  and expose build instructions and live-search alternatives separately in `hint`
  (#224).
- Batch inputs with oversized CSV or TSV fields report the file and line. A parsing error after valid rows preserves an existing output file (#216).
- Batch mode no longer destroys its input when standard input comes from the `-o` file
  (#195). `props -i - -o lib.smi < lib.smi` kept 179 of 5,000 rows and
  `cat lib.smi | props -i - -o lib.smi` 3,478, both with exit status 0. Input redirected
  from the output file is now refused, as `-i lib.smi -o lib.smi` already was, also when
  it is spelled `-i /dev/stdin`. The rows are written to a partial file
  (`FILE.<random>.part` beside the output, or in the temporary directory when nothing can
  be created there) and become the output when the run ends: piped input is read to its
  end first, a run that stops early leaves an existing output file untouched, and Ctrl+C
  keeps the rows finished so far in the partial file and says where it is. No run removes
  a partial file; a run says when some lie beside its output. An output that cannot be written (a
  missing directory, a read-only file) is reported before the first row is processed. An
  existing output with content is replaced by a new file with the same permissions, so a program
  that has the old file open keeps reading the old content. Where that would change more
  than the content, or cannot be done, the finished rows are written into the file
  instead: an empty file (which its maker may hold open), one with hard links, another
  owner or group, on Linux an access list or other extended attributes, a file in a
  read-only directory or mounted into a container. A device, a pipe or a name for an open
  descriptor (`-o /dev/stdout`, `-o >(gzip > out.csv.gz)`) is written directly, as
  before. The output no longer has to be readable, which had refused a write-only file,
  and `-o /dev/stdout` under a pipe on macOS.
- `compound_properties`, `medchem_profile`, and the JSON output of `props` and `triage` serialize molecular weight, LogP, and TPSA to three decimal places. Batch CSV uses the same precision for these descriptors (#162).
- Recognize mixed-case SDF and gzip suffixes, reject filenames without a chunk name, and reuse existing chunks named by older releases (#152).
- Batch inputs accept UTF-8 with a BOM, including standard input, without losing
  the first SMILES column or identifier (#113). Files that are not valid UTF-8
  report an actionable error instead of a traceback.
- `draw -o missing-dir/out.png`, and `search` / `substructure` when the data
  directory cannot be created (for example a wrong `PUBCHEM_FINDER_HOME`), ended in a
  Python traceback instead of a single `error:` line like `index build` already prints
  (#114). The write and the directory creation are now reported cleanly, naming the
  path and, when it is the one `PUBCHEM_FINDER_HOME` sets, the setting.
- `lookup` and the `pubchem ...` commands honour `--home DIR`. They now declare the option
  the README documents, and the shared PubChem client is built per data directory, so
  their response cache lands in `DIR/cache`, which is what `cache info --home DIR`
  reports (#161).
- Similarity search breaks score ties at the `top_k` cut by CID, so the answer no
  longer depends on FPSim2's thread order (#159). With identical fingerprints,
  as in aspirin and its 11C-labelled twin, `--top 1` could return either
  compound; the lower CID now wins. The search asks FPSim2 for one hit past the
  cut and widens the ask only while the cut is tied, instead of stopping at
  whichever tied compound FPSim2 happened to place in the slot.
- CLI commands and MCP tools can start on Linux without RDKit’s drawing libraries. Drawing reports which libraries are needed when they are missing (#175).
- SDF indexing skips records with no atoms and replaces a `PUBCHEM_SMILES` tag that
  RDKit cannot parse with a SMILES generated from the structure (#169). A chunk built
  before this fix keeps its stored values until its source file changes and is rebuilt.
- A failed SDF chunk download no longer ends a build that may already have run for hours.
  Timeouts, dropped connections and the 408, 425, 429, 500, 502, 503 and 504 answers from
  the mirror are retried, up to four attempts with the pause doubling from five seconds,
  and every attempt resumes at the bytes already in the `.part` file. The directory listing
  is retried the same way. A permanent answer (a 404, a checksum file that cannot be read)
  still fails on the first try (#121).
- Single-atom molecules in similarity-map drawings get an ordinary depiction instead of failing the whole image; other panels keep their similarity maps (part of #194).
- Molecule captions keep `µ` and other non-ASCII characters instead of drawing a box
  (part of #158). `IC50 5 µM` was drawn with the micro sign as the missing-glyph box, in
  `draw --legend` and in the `legends` of `draw_molecules`, because Pillow's built-in
  caption font has no glyph for `µ`. Captions in grids and similarity maps now use the
  first of DejaVu Sans, Arial and Liberation Sans that is installed, and the three-line
  wrap and its ellipsis measure with that font. Only the characters those fonts carry
  are drawn: Chinese, Japanese and Korean are still the box, and so is `µ` itself where
  none of the three is installed and the built-in font is used. Only the caption font is
  addressed here; the highlighting faults the issue also lists are not.
- SMILES written with explicit hydrogens on a ring double bond no longer come back as
  the other E/Z isomer (#185). `[H]/C1=C(/[H])CCCCCC1` is (E)-cyclooctene, and
  `compound_properties`, `props`, `standardize`, `medchem_profile` and the drawings all
  answered with the Z form; `standardize` returned the flipped structure with
  `changed: false`, and `compare` scored the two spellings 1.0, because ECFP4 and MACCS
  do not see double-bond geometry, so nothing in the output gave it away. The
  explicit-hydrogen spelling of 4 of the 1,932 demo drugs read as a different isomer
  from their PubChem spelling: pacritinib, simeprevir, paritaprevir and glecaprevir.
  RDKit drops the written-out hydrogens as it parses and moves the direction of a
  removed bond onto the ring-closure bond with the wrong sense; 2026.09.1 and 2026.09.3
  both do it. The service and the drawing path now share one parser, which keeps those
  hydrogens while parsing and rebuilds the bond directions from the double-bond stereo
  afterwards. `compare` scores and local index hits are unchanged, since their
  fingerprints never saw the geometry.
- `substructure_search` and `substructure` match a SMILES fragment with an open
  valence or a `*`, instead of finding nothing and reporting the search as complete
  (part of #186). A bracket atom whose valence is not filled, such as the `[N+]` of
  `[N+](=O)[O-]`, carries unpaired electrons, and only an atom with the same count
  matched: the query found 0 of the demo set's 36 nitro compounds, and nothing on a
  444,793-compound index where 27,245 candidates were checked, both with
  `exhaustive: true`, which reads as "no indexed compound has a nitro group".
  `[NH]C(=O)`, `[OH]` and `[N+]` found nothing of 736, 1,766 and 1,585 demo
  candidates in the same way, and a `*` matched only dummy atoms. A SMILES query is
  now read as a query molecule, as SMARTS mode already read it: `[N+](=O)[O-]`
  returns the demo set's 36 nitro compounds, and `*` matches all 1,932 of its
  compounds, of which at most `max_hits` (1,000) are returned. SMARTS mode, and a
  query with no open valence or `*`, are unchanged. A SMILES-mode `[OH]` or `[NH2]`
  matches any oxygen or nitrogen, which is how `C(=O)[OH]` was already read; the tool
  description still does not say how the two modes read the same string, and still
  tells models to pass the query to `draw_molecules` as the SMARTS.
- `draw_molecules` with `highlight="diff"` (and `draw --highlight diff`) no longer marks
  a ring the molecule shares with the reference as new because of the order the
  reference's SMILES is written in (part of #193). The shared core was laid on the
  reference's first match and never re-chosen, so with cyclohexylbenzene written
  `C1CCCCC1c1ccccc1` the core sat on the reference's saturated ring while it sat on the
  molecule's aromatic one, and every core atom counted as changed: benzene came back with
  all 6 of its atoms highlighted as new, toluene 7 of 7 and chlorobenzene 7 of 7, where
  the same reference written `c1ccccc1C1CCCCC1` highlighted nothing, the methyl and the
  chlorine. Atorvastatin had 40 of its 41 atoms highlighted, the phenyl it shares with
  the reference among them, and procyclidine as PubChem writes it marked the phenyl ring
  of a fragment it contains as added while leaving the cyclohexyl one alone. The
  reference's match and the molecule's are now chosen together, keeping the pair with the
  fewest aromatic-to-saturated flips, and up to 2,000 ways of laying the core are now
  tried on the reference as well as on the molecule: both spellings give nothing, the
  methyl and the chlorine, and both procyclidine fragments nothing. Where several
  placements of the core tie on flips the first one found is still used, so the
  reference's spelling can still decide which of several equally good rings is shown as
  shared: atorvastatin against cyclohexylbenzene keeps its fluorophenyl unhighlighted
  when the reference is written `C1CCC(CC1)c1ccccc1` and its other phenyl when it is
  written `C1(c2ccccc2)CCCCC1`, 35 of 41 atoms highlighted either way. The common-core
  search, its time limit, the RASCAL fallback and the "difference not computed" caption
  are unchanged.
- Ctrl+C during `index build` no longer leaves an index marked complete with a
  compound's substructure bits missing, and ends the command on one line with exit
  130 rather than exit 0 or a `KeyboardInterrupt` traceback (part of #196). RDKit's
  substructure matcher installs its own SIGINT handler while a match runs, so a
  Ctrl+C ended that match early and was never raised in Python: 8 of 9 interrupted
  one-file builds held exactly one compound whose pattern fingerprint had lost 12 to
  81 bits, and 6 of those went on to print "Index ready" and exit 0. A substructure
  search for that compound's own SMILES then returned 1 of its 2 copies, with
  `exhaustive` true and no warning, and `index build` again said "index up to date";
  Morgan fingerprints were identical in all of them, so similarity search was not
  affected. Eight-file builds exited 130 but still left one damaged compound in 6, 1
  and 5 of their 8 pattern chunks. Pattern fingerprinting now always runs in worker
  processes that block SIGINT for their whole life, including a one-chunk build and
  `index build --demo`, which used the main process; a chunk raises before its json
  marks it done, and the parent drops the queued chunks and terminates the running
  workers. Chunks finished before the Ctrl+C are kept and a re-run carries on from
  them, except under `--demo`, which builds in a temporary directory and so starts
  again. Windows has no per-thread signal mask, so the masking is skipped there and
  Ctrl+C still reaches the workers. A pattern chunk an earlier release marked
  complete keeps its bits: nothing names it, and the build still says the index is
  up to date.
- A PubChem reply that the tool cannot read is no longer cached, so the error is not
  replayed from disk for the next 7 days (part of #198). The body was stored as soon
  as PubChem answered 200, before any parser had seen it, so a maintenance notice
  (`{"status": "maintenance"}`) for `pubchem_description`, a `pubchem_synonyms` body
  whose `Information` entries were strings, and a `pubchem_lookup` property row whose
  `MolecularWeight` was an object each failed once against PubChem and then from the
  cache on every later call, in a new server process too, with no request sent: one
  faulted description reply made 12 of 12 `pubchem_description` calls fail, 11 of them
  from the cache. `PubChemClient.request` now takes the caller's parser and runs it
  before a body is stored, and the property, structure-search, description, synonyms,
  xrefs, assay summary and annotation calls all pass theirs. A cached entry its parser
  rejects is ignored and the request goes to PubChem again, which replaces the entry
  once a reply parses, so one written by an earlier release stops being replayed
  without `cache clear`. The first call still fails; it is the repeat that now reaches
  PubChem again. A damaged cache file still ends `cache info` and `cache clear` in a
  traceback, and an entry dated in the future still never expires.
- `pubchem_annotations` names the entries it cannot read instead of dropping them
  without a trace (part of #202). PubChem serves some entries as external tables, and an
  entry with no readable text was skipped: CID 23665637's Drug and Medication
  Information came back `annotations: []`, `n_total: 0`, `truncated: false`, though
  PubChem has three entries there (ClinicalTrials.gov, EU Clinical Trials Register, EMA
  Drug Information), and aspirin's Food Additives and Ingredients came back the same
  way. In 21 of the 40 sections that returned data, 160 of 1,442 entries were dropped
  this way, 19 of 48 in aspirin's Drug and Medication Information. The result now
  carries `unread`: the section path and name of every entry with no readable text,
  tables and images alike, with PubChem's row count in brackets where it gives one. The
  tables themselves are still not read, so `annotations` and `n_total` count what could
  be read as before, and `unread` carries no link to the page. It reaches the MCP tool's
  result and `pubchem annotations --json`; the command's plain output is unchanged.
- A file `index build --sdf` refuses because one ID stands for different compounds no
  longer blocks every later build (part of #215). The refused chunk stayed complete in
  the chunks directory, so the next build took it up and failed with the same
  collision, whatever it was asked to do: adding another library, removing substructure
  search, and `index build --with-substructure`, the command `index status` itself
  printed to add it. `index status` meanwhile said `ready` with `unmerged_chunks` empty
  and no hint, and the only trace was `chunks_built` 2 against `chunks_in_index` 1. The
  refusal now unmarks the chunk it names, so no later merge takes it, and says that it
  "is not kept as a chunk" in place of asking for `<home>/chunks/<name>.json` to be
  deleted by hand. Where the refused chunk is one the index already holds, it is
  unmarked all the same: `index status` lists it in `unmerged_chunks` and warns that
  the index is behind its files, similarity hits from it come back without a structure,
  and substructure search and the next merge leave its compounds out, until it is built
  from its file again; the hint still names `index build --sdf FILE`, which the
  collision refuses again while it stands. Which of the two files the message names is
  decided as before, and that file is the one unmarked: a run that indexes a library
  again next to a new file reusing its IDs can still name the library.
- Structural alerts index the atoms of the input SMILES when it is written with explicit
  hydrogens (part of #219). `medchem_profile` and `triage` numbered `alerts[].atoms`
  against the parsed molecule, from which RDKit has removed those hydrogens, while the
  field reads "indices of the matched atoms in the input SMILES": for aspirin written
  `[H]C([H])([H])C(=O)Oc1ccccc1C(=O)O`, the `phenol_ester` alert reported atoms 0-9,
  three of them the written hydrogens, where the matched atoms are 1 and 4-12. An input
  without explicit hydrogens was already right and is unchanged, and the misleading
  alert names and garbled references that #219 also reports are untouched.
- `pubchem_substructure_search` and `pubchem substructure` ask PubChem to match the
  stereocentres and isotope labels a query carries, instead of reporting hits that
  ignore them as "every hit contains the query as a substructure" (#225). The
  (S)-thalidomide query `C1CC(=O)NC(=O)[C@H]1N2C(=O)C3=CC=CC=C3C2=O` returned 50 hits,
  the (R) enantiomer (CID 75792) and the racemate (CID 5426) among them, of which 3
  carried the drawn centre by RDKit's check; the d5 query
  `[2H]C([2H])([2H])C([2H])([2H])OC1=CC=CC=C1C(=O)O` returned 25 compounds with no
  label, 2-ethoxybenzoic acid (CID 67252) first. A query with a stereocentre, or with a
  double bond whose geometry is drawn (`C/C=C/C`, not `CC=CC`), now sends
  `Stereo=exact`, one with an isotope label `MatchIsotopes=true`, and the note then says
  the labels were matched as drawn. A query with neither sends the same request and
  keeps its old note, and the local `substructure_search` over an index still ignores
  stereo.

- The RDKit exclusion 2.2.3 added never covered the fault it was for, and the repair it
  gave does not work. RDKit 2026.9.3, published on 2026-11-30, shipped the same broken
  macOS wheels as 2026.9.2: `MurckoDecompose` raises `RuntimeError: bad any cast`, so
  `triage`, the `medchem_profile` tool and grouping search hits by scaffold crash on
  Apple silicon. RDKit replaced those wheels on 2026-12-11 under the same version,
  with build tag 1, which no version specifier can tell apart from the first build, so
  `!=2026.9.2` never applied and upgrading pubchem-finder leaves an RDKit that is
  already installed alone. Fetch the wheel again instead: `uvx --refresh`, or
  `pip install --force-reinstall --no-cache-dir rdkit`. The daily smoke test of the
  published wheel is what found it, failing every day between those two dates.

## [2.2.3] - 2026-11-11

### Fixed

- On an Apple-silicon Mac, everything that needs a Bemis-Murcko scaffold crashed with
  `RuntimeError: bad any cast`: `triage`, the `medchem_profile` tool, and grouping
  search hits by scaffold. RDKit 2026.9.2, published on 2026-11-11, raises it from
  `MurckoDecompose` for every molecule in its macOS wheels (its Linux wheels are fine).
  A new install picks the newest RDKit, and `uvx` can pick it up on a later start, so
  setups that had worked were hit as well. That RDKit release is now excluded until a
  fixed one is published. To repair an install that has it, run
  `pip install -U pubchem-finder`, or start it once with `uvx --refresh`. A command
  that pins an older pubchem-finder (`pubchem-finder==2.2.2`) keeps the fault until
  the pin moves.

  One side effect, on Linux without the X11 libraries (a slim container): RDKit
  2026.9.2 was the first release that starts there. The earlier releases, which
  installs get again, need `libxrender1`, `libxext6` and `libexpat1` as before; the
  README's Troubleshooting section now says so.

## [2.2.2] - 2026-11-11

### Fixed

- `pubchem_bioactivity` listed measurements that are not potencies among a compound's
  "most potent" results (#103). PubChem puts every value reported in micromolar into
  one column, so enzyme rates (Vmax, Km), plasma concentrations and solubilities were
  ranked with IC50 and Ki values: for quercetin, two Vmax values came 4th and 5th. Only
  IC50, EC50, AC50, Potency, Ki, Kd, ID50, ED50, MIC and GI50 are ranked now, each
  result carries its gene ID, and the descriptions say "lowest potency-type values"
  and to check the assay. Which measures belong on that list is open in #101.
- `top_targets` counts each gene once (#103). PubChem lists a gene under a UniProt
  accession, NCBI protein IDs or none, and each spelling was a separate target, so
  counts were too low and real top targets dropped out: for quercetin, ESR1 now has
  14 active assays (was 11) and CYP1A2 is back in the top five. A row that gives the
  accession without a gene is counted under the gene the same table gives for that
  accession (ChEMBL's rows often lack it): imatinib listed ABL1 twice, with 141 and
  49 assays, and now once with 190. A protein that PubChem lists under two gene IDs
  (isoniazid's InhA, calmodulin) is one target as well, and `most_potent` lists a
  result once however many rows repeat it: per gene, or per protein of a receptor
  (nicotine's top five were one binding assay, once per nAChR subunit). The accession
  shown for a gene is UniProt's whenever the table has one, also when only non-active
  rows carry it.
- A CID that PubChem does not have is "not found" (#104). `pubchem_lookup` by CID and
  `pubchem://compound/{cid}` returned an empty record, `pubchem_bioactivity` said "not
  tested" and `pubchem_xrefs` reported zero references, because PubChem answers a
  missing compound and a compound without data alike. The same holds for a lookup by
  SMILES or InChIKey of a structure PubChem does not have, which returned a record
  with CID 0 and a link to `/compound/0`: it now raises `CompoundNotFound`, so code
  that tested for `cid == 0` or an empty title has to catch that instead. A lookup of
  several CIDs at once returns the ones that exist and leaves the others out.
- `lookup` says how to look up something that is not a name. `lookup 2244` and
  `lookup <SMILES>` answered "No CID found ... the given name"; the error now adds
  `--by cid`, `--by smiles` or `--by inchikey`, and the README shows it.
- `draw_molecules` with `highlight="diff"` (and `draw --highlight diff`) no longer
  marks almost the whole molecule as changed. The common-substructure search has a
  2-second limit, and when it ran out the few atoms found so far were taken for the
  answer: dolutegravir drawn against cabotegravir had 28 of its 30 atoms highlighted,
  where 5 differ. About one analogue pair in eleven hit the limit. A search that was
  cut short is no longer used; a second method (RDKit's RASCAL, which answers for
  close analogues in milliseconds) is asked instead. It is not asked about
  macrocycles, not believed when its answer is implausibly small, and not asked when
  the first search was stopped by a busy machine without having worked (that search
  is repeated once); then, and with RDKit 2024.09, the panel has no highlights and
  its caption says "difference not computed". Stereoisomers and other molecules with
  the same atoms and bonds need no search at all. In Python,
  `drawing.diff_highlights` now returns a third list, the positions of the panels
  that were not computed.
- `highlight="diff"` no longer shows a changed ring as unchanged, or a molecule that
  shares nothing with the reference as identical to it. An aromatic ring matched a
  saturated one (a phenyl that became cyclohexyl was drawn without any highlight),
  and a molecule with no common substructure was drawn blank, like an exact copy.
  Atoms whose ring went from aromatic to saturated, or back, are now highlighted, and
  a molecule that shares nothing is highlighted whole.
- `standardize` keeps sulfoxides as `S=O`. RDKit's cleanup redraws them `[S+]-[O-]`,
  so the "standardized" omeprazole no longer matched omeprazole: 0.63 against itself
  in a similarity search, no substructure hit, a different QED and a Brenk alert for
  a charged sulfur that the drug does not have. 15 of the 1,932 demo drugs were
  affected, and the `triage_structures` prompt standardizes before it profiles.
- `standardize` no longer returns the counter-ion or a ligand as the parent. For
  pyrantel pamoate it returned pamoic acid, for diatrizoate meglumine the meglumine
  and for fosfomycin tromethamine the tromethamine (RDKit's "largest fragment" counts
  hydrogens); cisplatin came back as ammonia, carboplatin and oxaliplatin as their
  ligands, sodium chloride as HCl. The parent is now the organic component with the
  most heavy atoms, passing over about 70 common salt formers and solvents (pamoate,
  meglumine, tromethamine, tartrate, citrate, benzathine, carbonate, ethanol) while
  the input has another. A compound of a metal other than an alkali or alkaline-earth metal,
  drawn with bonds or as ions, and an input with nothing organic in it are returned
  as given with a `note`. The new `removed` field lists every fragment left out, and
  the note says when one of them is an organic component that is not a common
  counter-ion (the other half of a two-drug mixture) or a metal such as lithium. The
  CLI prints both on stderr, and batch output gains `removed` and `note` columns.
  Salts of zinc, iron, silver or bismuth are no longer stripped to the acid: they
  come back as given, with the note. In Python,
  `MoleculeStandardizer.standardize_detailed` returns the same three parts, and the
  `triage_structures` prompt tells the assistant to pass `removed` and `note` on.
- `index build --sdf` could leave an index that searched an old version of a file while
  reporting it ready (#102). 2.2.1 rebuilt the chunk of a changed file but decided whether to
  merge from what the same run had done, so a rebuild that failed part-way (a full disk,
  Ctrl+C, a damaged file) was followed by a run that merged nothing. Each chunk build
  now has an id, the index records the ids it holds, and `index build` merges whenever
  they differ. An index that 2.2.1 merged from `--sdf` files is merged once more the
  next time it is built on, which repairs one already in that state; the build says
  that this is why it merges.
- `index build --sdf` refuses files in which one ID stands for different compounds.
  A hit's structure is looked up by its ID, so two vendor files that each number their
  records from 1, a file that uses an ID twice, or a library numbered from 1 next to
  PubChem's chunks were merged without a word and then searched wrongly: aspirin came
  back with paracetamol's structure at similarity 1.000, and a benzene substructure
  search found 2 of the 4 compounds containing it. The build now stops before merging,
  names the ID, both structures and both files, and says which file to renumber. The
  same compound in two files is still merged, also when they draw it differently
  (Kekulé or aromatic, acid or anion, with or without stereo); a salt and its parent,
  or two tautomers, are different compounds here. An index built earlier from such
  files stays as it is until its next build.
- A rebuilt `--sdf` chunk is no longer read together with the fingerprints of the file
  it replaced. Its records went live when its files were swapped in, while the index
  kept the old fingerprints until the merge: after a build that failed or was stopped
  in between (and for a running server, during every rebuild), a hit carried whatever
  structure the new file had under the same ID, and `index status` said ready. With
  IDs that were renumbered between exports, a search for aspirin returned caffeine's
  structure at similarity 1.000. Searches now leave such a chunk's structures out and
  carry a `warning` saying which file to build again (batch mode prints it once on
  stderr); `index status` lists it in `unmerged_chunks`; a build that fails after
  replacing chunks merges them before it reports the failure; and a failed merge no
  longer says "The current index is unchanged" when a chunk was replaced. Hits are
  judged against the merge that produced them, so a build that finishes between a
  search and the lookup of its hits cannot pair them either, and a substructure search
  that had to leave candidates out no longer calls itself exhaustive.
- An `--sdf` file whose name contains `[`, `*` or `?` is read back by that name. The
  chunk files of `lib[1].sdf` were looked up as a pattern, which matches `lib1` and
  not `lib[1]`: its hits came back without a structure, or with the structure
  `lib1.sdf` has under the same ID.
- A chunk being rebuilt is replaced only when its new files are complete, and every
  check runs first (#102). 2.2.1 deleted the old chunk up front, so a build that was then
  refused (for example because RDKit had changed since the other chunks were built) or
  that failed had already lost it. A failed build also leaves no `.tmp` files behind.
- A file with no usable record does not replace a chunk that has some. An export that
  failed (0 bytes, a saved error page) or whose IDs were no longer numbers was
  fingerprinted into an empty chunk that took the place of the last good one: with one
  library the index stayed "ready" on fingerprints without records and every later
  build failed with "No built chunks"; with several, the library left the index
  without a word. The build now stops, keeps the chunk and says how to take the
  library out of the index if that is what was meant.
- `index build --sdf` keeps the chunk of a file that only moved (same size and
  modification time) instead of refusing it, compares chunk names without case
  (`Library.sdf` and `library.sdf` are the same files on macOS and Windows), and says
  so when one file is given twice. Chunks that already exist keep their spelling, so
  an index holding both `Library` and `library` (possible on Linux until now) still
  builds. A chunk built by 2.2.0 or earlier does not record its file and is rebuilt
  once from the file passed for it, as in 2.2.1. When the file a chunk was built from
  is gone and another one has its name, the refusal says where to put the new file to
  replace the chunk, instead of "Rename one of them".
- `index build` warns when a merge leaves out a chunk that is in the index but no
  longer complete on disk (a rebuild killed in the middle of its swap), and says so
  when it finishes a substructure build that an earlier run started.
- `index build --sdf` skips records whose ID the index cannot hold (#105). FPSim2 keeps
  IDs as 32-bit numbers, so an in-house registry number above 4,294,967,295 was indexed
  under that number modulo 2^32: a search returned another compound's ID, with its
  PubChem link, at similarity 1.0. Such records are now counted as skipped, also when
  the title line holds another number. IDs must be plain digits: `²` and other
  non-ASCII digits are no longer read as numbers, here or in `pubchem://compound/{cid}`;
  leading zeros are fine. Upgrading does not repair an index built from such a file:
  `index build --sdf` on the unchanged file keeps its chunk. Save the file again (or
  `touch` it) so the chunk is rebuilt, or build in a new `--home`.
- `index build --sdf` says why records were skipped when their IDs are the reason,
  naming the first one. ChEMBL, ZINC and vendor files, whose IDs are not numbers, used
  to end in "0 compounds" and "No built chunks" with nothing else.
- A name that is not UTF-8 on a record's title line (a Windows-1252 `±` or `µ`) no
  longer stops `index build --sdf` when the ID is in the `PUBCHEM_COMPOUND_CID` tag;
  a field that cannot be read is left empty.
- A cut-off or damaged `.sdf.gz` is reported as that, with the file's name, instead of
  as `<Boost.Python.function object at 0x...> returned a result with an exception set`.
- Substructure search is no longer dropped when its merge is interrupted (#120). The
  index goes without it while the pattern database is merged; a build stopped there
  used to come back without substructure search, call itself up to date, and delete
  the per-chunk pattern data on the next build that added compounds. Running the build
  again now finishes it, and only `--without-substructure` removes pattern data
  (including what an unfinished `--with-substructure` left behind). A failed pattern
  merge no longer says the index is unchanged.
- `pubchem_xrefs` keeps the registry IDs and PubMed articles when the patent request
  fails for any reason, not only a timeout: a dropped connection, a 500 or 502, or a
  cut-off answer used to fail the whole call. The note says why patents are missing,
  and that for the most-patented compounds (water, ethanol) PubChem's 30-second limit
  is reached every time.
- Two messages told people to run a bare `pubchem-finder ...` command, which most
  users, who start the server through `uvx`, do not have: the note on searches of the
  demo set, and the advice after an RDKit or FPSim2 upgrade. Both now give the full
  `uvx` command for the running version, the note names the command for the search
  that ran (similarity or substructure), and the upgrade advice also fits indexes
  built from your own files.
- The Caddy example in docs/clients.md could not work: with the server on its default
  loopback bind, Caddy passed the public `Host` header through and every MCP request
  was refused with a 421, while the suggested `/health` check still passed. The example
  now rewrites `Host`, and the check is an MCP request sent through the proxy with
  `curl`. The page also says how clients send the proxy's credentials and that clients
  running in a web page are not supported through it.

### Changed

- README: a "What leaves your machine" section says which tools send what to PubChem
  and which send nothing, and which of the built-in prompts point the assistant at
  PubChem. docs/clients.md marks sharing one server over HTTP as experimental and
  points to #125. ROADMAP.md follows the new milestones.
- Requests to PubChem no longer return NCBI's session cookie. A long-running server
  shares one HTTP client, so every later request of that server, for every user of a
  shared one, went out under the same session ID.
- The `find_analogues` prompt offers PubChem's live search when only the demo set was
  searched and asks first, instead of running it: that search sends the structure to
  PubChem.
- docs/clients.md and `examples/mcp_client.py` build the first index with
  `--with-substructure`, as the README does; without it, substructure search stopped
  working once the index replaced the demo set.

## [2.2.1] - 2026-11-04

### Fixed

- Parallel local searches no longer risk corrupting memory. FPSim2 releases its reference
  to an in-memory fingerprint array without holding the GIL, so two threads searching the
  same index at once (parallel MCP tool calls, or several clients over HTTP) raced on the
  array's reference count, the same fault as chembl/FPSim2#140. In-memory similarity
  searches and substructure screens now run one at a time per index.
- Oversized structures are refused with an error that names the limit, instead of
  crashing or stalling the server: SMILES and SMARTS are capped at 10,000 characters and
  1,000 atoms (the largest drug in the demo set has 492). An 80,000-character chain
  overflowed RDKit's recursive SMILES writer and killed the MCP server process. A
  similarity-map request draws at most 2,500 atoms, and molecules over 100 atoms keep
  RDKit's own layout instead of being aligned to the shared core: a 600-atom chain took
  41 s with the GIL held, which stalled every client of an HTTP server. Scaffold grouping
  skips polymer-sized hits.
- Batch mode no longer destroys its input. `props -i compounds.csv -o compounds.csv`
  (and `standardize`, `triage`, `search`, `substructure`) emptied the file before reading
  it. Writing over the input is now refused, and the input is opened and its header
  checked before the output file is touched, so a bad input leaves an existing output
  file as it was.
- `index build --sdf` no longer loses compounds when files share a name. Each file becomes
  a chunk named after it, so `--sdf vendor_a/library.sdf --sdf vendor_b/library.sdf`
  kept only one of them, while reporting both as built, and a file with the same name
  in a later run was skipped as already built. Both are now refused with a message that
  says to rename one. Chunks record the file they were built from, and running the
  command again after a file changed rebuilds its chunk instead of skipping it.
- `pubchem_xrefs` no longer fails for well-studied compounds when PubChem runs out of
  time listing their patents (#90): patents, most of the response (3.1 of 3.6 MB for
  aspirin), are fetched on their own, and if that request times out the registry IDs and
  PubMed articles are still returned, with `unavailable: ["PatentID"]` and a `note`.
- A PubChem timeout on a lookup suggests a retry; only similarity and substructure
  searches suggest a narrower query. Timeout messages no longer call every request a
  search.

## [2.2.0] - 2026-11-02

### Added

- Local similarity and substructure search work on first use: until an index is built,
  they search a built-in demo set of 1,932 FDA-approved drugs (PubChem's parent compounds
  of what it links to Drugs@FDA, public domain), built into the data directory in about a
  second on the first search. Results say so with `search_scope: "demo"` and a `note`
  that points to PubChem's live searches and the build command; `index_status` reports
  `search_scope` and `demo_compounds`. Once an index is built, searches use it without a
  restart. `index build --demo` builds the demo index ahead of time and
  `PUBCHEM_FINDER_DEMO=0` turns the fallback off. `scripts/build_demo_set.py` regenerates
  the data.
- Three MCP prompts start common workflows by name (in Claude Code,
  `/pubchem-finder:compound_dossier aspirin`): `compound_dossier` (a cited profile:
  identity, structure, safety, pharmacology, bioassay targets), `find_analogues` (close
  analogues grouped by scaffold and drawn with what changed, optional `threshold`) and
  `triage_structures` (medicinal-chemistry triage of comma-separated SMILES, ranked).
- Two MCP resources: `pubchem://compound/{cid}` (a PubChem compound record as JSON; in
  Claude Code, `@pubchem-finder:pubchem://compound/2244`) and `pubchem://index/status`.
  Errors say what went wrong: an unknown CID is "not found", other failures name their
  cause.
- The index manifest records an index format version. A pubchem-finder that meets an
  index written in a newer format says so and what to do, instead of misreading it.
  Indexes from 2.1 and earlier are format 1 and keep working.

### Changed

- When there is no local index, the message (and `index_status`) gives a command that
  runs from any terminal: `uvx --python 3.14 pubchem-finder==<version> index build --limit 1
  --with-substructure`, with `--home` when the server uses another data directory, and
  what it costs (PubChem's first chunk is now a 323 MB download). Plugin and MCP users
  have no `pubchem-finder` command on their PATH, so the old hint didn't run for them.
  `index build` shows download progress.
- `similarity_search`, `substructure_search` and `pubchem_annotations` ask Claude Code to
  show results of up to 100,000 characters inline (`anthropic/maxResultSizeChars`); by
  default it saves results over 50,000 characters to a file instead, which large searches
  can pass.
- The Claude plugin runs 2.1.1 and passes `--python=3.14` to uvx, like the other
  documented launch commands, so plugin users get the tool annotations and stay off
  Python 3.15.

### Fixed

- In-memory searches no longer risk failing with "Chunk N worker died: ...
  GenericSearch(): incompatible function arguments" or crashing the server. FPSim2 0.7.4
  updates the fingerprint arrays' reference counts unsafely when it splits a search
  across threads, and can free them mid-search; searches now run in the calling thread.
  Seen on Python 3.11, where it made long sessions and batch searches fail; reference
  counts drift on 3.12 too.
- The declared minimum versions work again: Pillow 10.1 (`draw_molecules` needs
  `ImageFont.load_default(size=...)`; with Pillow 10.0 it failed) and typer 0.16 (0.15
  crashed on usage errors with click 8.2 or later). CI now runs the tests against the
  lowest allowed version of every direct dependency.

## [2.1.1] - 2026-10-28

### Added

- Every MCP tool has a title and annotations (read-only, non-destructive, idempotent;
  open-world for the `pubchem_*` tools, which call PubChem), as Anthropic's Software
  Directory Policy requires. The server reports its title, website and icon, and the
  MCP registry entry shows the icon.
- docs/clients.md has a tested setup for VS Code with GitHub Copilot, the first from an
  outside contributor (@ashwinruke, [#37](https://github.com/MysterionRise/pubchem-finder/pull/37)).
  Its notes cover a Copilot quirk worth knowing: the model can show a `similarity_search`
  step and still report compounds and scores the tool never returned.

### Changed

- The documented launch commands, the example client and the MCP registry entry pass
  `--python 3.14` to uvx. uvx uses uv's newest Python whatever the package supports, and
  on Python 3.15 FPSim2, numexpr and ndindex publish no wheels yet, so installing
  compiles them (about half a minute with a C/C++ compiler) or fails without one. CI
  checks that dependencies install from wheels on Python 3.11 and 3.14 on Linux, macOS
  and Windows, and a weekly job reports when Python 3.15 catches up.
- The Claude plugin runs one pinned release (`uvx pubchem-finder==2.1.0 mcp`), ships a
  lockfile (`plugins/pubchem-finder/pyproject.toml` and `uv.lock`: the exact dependency
  set, from PyPI with hashes) and has an icon and documentation and support links, as
  Anthropic's plugin directory requires. `make plugin-lock VERSION=...` points it at a new
  release; tests keep its files in step and never ahead of the package.

### Fixed

- Extending an index after an RDKit or FPSim2 upgrade no longer leaves it unusable:
  `index build` checks which versions fingerprinted the existing chunks before
  downloading anything and says what to do, and a failed merge keeps the previous index
  searchable (the merged file replaces it only when complete). Chunks record their RDKit
  and FPSim2 versions, and pattern chunks are rebuilt when FPSim2 changes.
- Indexes whose chunks overlap (for example an `--sdf` file repeating compounds of a
  PubChem chunk) no longer return the same CID twice from `similarity_search` or
  `substructure_search`.
- Unexpected failures in MCP tools (a damaged cache or index file, a disk error) reach
  the assistant as a short error naming the problem instead of a bare "Error
  executing tool". The PubChem response cache falls back to the network when it can't
  be read or written, and caches only JSON objects. `index status` and `index build`
  report such errors without a traceback.

## [2.1.0] - 2026-10-26

### Added

- **MCP over streamable HTTP:** `pubchem-finder mcp --transport http [--host 127.0.0.1]
  [--port 8000]` serves the same 17 tools at `http://HOST:PORT/mcp` for clients that
  connect to a URL and for one shared index on a team machine. stdio stays the default.
  `GET /health` reports the version. The server has no authentication or TLS of its own;
  docs/clients.md, "Over HTTP", explains the reverse-proxy setup and the shared PubChem
  rate limit ([#33](https://github.com/MysterionRise/pubchem-finder/issues/33)).
- `pubchem-finder mcp --home DIR`, like the other commands.
- The server is listed in the [MCP registry](https://registry.modelcontextprotocol.io)
  as `io.github.MysterionRise/pubchem-finder` (`server.json`; the release workflow
  publishes each version), and a Claude plugin (`/plugin marketplace add
  MysterionRise/pubchem-finder`) installs it in Claude Code and Cowork.
- Python 3.14 is tested in CI and listed in the classifiers.
- `examples/mcp_client.py`: the MCP tools from plain Python with the official client, the
  starting point for agent-framework examples ([#34](https://github.com/MysterionRise/pubchem-finder/issues/34)).
- Reviewing client-setup contributions: the pull request template asks for the tool
  calls as the client showed them, docs/clients.md says what reviewers check, and a
  repository skill (`.claude/skills/review-client-setup`) reproduces the reported
  answers with the project before the maintainer posts a review.
- `scripts/smoke.py --url` runs the MCP checks against a running HTTP server; CI does so
  with the installed wheel, and an end-to-end test starts the HTTP server on Linux, macOS
  and Windows.

### Changed

- PubChem's similarity and substructure hits are now re-scored with the local index's
  default fingerprint (ECFP4, 1024 bits) instead of 2048 bits, so `ecfp4_similarity` is
  comparable with `similarity_search` as the docs said. `compare` keeps 2048 bits and says so.

- The unused `slow` test marker is gone, so `pytest` runs everything (the suite takes
  about ten seconds). The source distribution no longer ships the demo media.

### Fixed

- CITATION.cff said 2.0.0; a test now keeps it, `server.json` and the plugin manifest
  in step with the package version.
- Concurrent MCP tool calls could exceed PubChem's limit of 5 requests per second: the
  shared client's throttle now holds a lock across its wait.

## [2.0.1] - 2026-10-22

Documentation release: the package's code and behaviour are unchanged.

### Added

- An animated walkthrough at the top of the README: a similarity search for aspirin and a
  SMARTS substructure search, rendered from real results on PubChem's first 444,794
  compounds. `scripts/demo_media.py` collects the results from an index and renders the
  GIF and MP4 (`docs/media/`); the real-data workflow renders it on every run.
- `docs/clients.md`: how to run the MCP server in clients other than Claude (Cursor,
  VS Code, Windsurf, Zed, JetBrains, Codex, LM Studio...), with a quick check and a
  status table. Tested setups are welcome, see
  [#23](https://github.com/MysterionRise/pubchem-finder/issues/23).

### Fixed

- Images and links in the README now use absolute URLs, so they show on PyPI too.
- A download test that failed in 1 run in 256.

## [2.0.0] - 2026-10-22

A complete rewrite. PubChem Finder is now a command-line tool, a Python library and an
MCP server that lets Claude (or any MCP client) search PubChem by chemical structure,
with a local index you can build on a laptop.

### Added

- **MCP server over stdio** (`pubchem-finder mcp`) with 17 tools for Claude Desktop,
  Claude Code and other MCP clients.
- **Local similarity search.** `index build` downloads PubChem's SDF files (or indexes
  your own), fingerprints them with RDKit (ECFP4 by default) into an
  [FPSim2](https://github.com/chembl/FPSim2) index with Parquet metadata, and searches
  it exactly, in memory or from disk. Builds run in parallel and resume after an
  interruption.
- **Local substructure search** (`index build --with-substructure`, `substructure`):
  an RDKit pattern-fingerprint screen, then an exact atom-by-atom match. SMILES or
  SMARTS queries, results in CID order.
- **PubChem knowledge tools:** lookup by name, CID, SMILES or InChIKey; PubChem's own
  similarity, substructure and identity searches (hits re-scored with ECFP4); synonyms
  and CAS numbers; cross-references (registry IDs, PubMed, patents); descriptions;
  curated page sections such as GHS classification, pharmacology and toxicity, each
  attributed to its source; bioassay summaries. Responses are cached for 7 days.
- **Chemistry tools:** RDKit descriptors and Lipinski check, standardization, ECFP4 and
  MACCS comparison, med-chem triage (QED, synthetic accessibility, Lipinski/Veber,
  PAINS/Brenk/NIH alerts, Murcko scaffold), and structure drawings that highlight a
  SMARTS pattern, what changed relative to a reference, or a similarity map.
- **Batch mode** for `props`, `standardize`, `triage`, `search` and `substructure`:
  `.smi`, `.csv` or `.tsv` in, CSV out, with an error column for bad rows.
- **Testing:** the suite runs on Linux, macOS and Windows; the built wheel is installed
  and smoke-tested on all three; live PubChem tests run weekly; a real-data workflow
  builds an index from PubChem's own files and calls every tool.

### Changed

- Python 3.11 to 3.13, packaged with uv and hatchling, linted with ruff, type-checked
  with mypy in strict mode.

### Removed

- The 2020 Indigo + Elasticsearch indexer, the cookiecutter template and the Docker
  files. They remain in the git history before commit `06619d9`.

## 1.x (2020)

An Indigo + Elasticsearch indexer for PubChem SDF dumps. It was never released as a
package.

[Unreleased]: https://github.com/MysterionRise/pubchem-finder/compare/v2.2.4...HEAD
[2.2.4]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.2.4
[2.2.3]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.2.3
[2.2.2]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.2.2
[2.2.1]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.2.1
[2.2.0]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.2.0
[2.1.1]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.1.1
[2.1.0]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.1.0
[2.0.1]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.0.1
[2.0.0]: https://github.com/MysterionRise/pubchem-finder/releases/tag/v2.0.0
