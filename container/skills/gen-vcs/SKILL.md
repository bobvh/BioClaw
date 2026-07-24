---
name: gen-vcs
description: Genetic engineering version control with Gen. Use when the user wants to use Gen's sequence-graph engine for importing, editing, branching, merging, syncing, or exporting DNA constructs, plasmids, genomes, or combinatorial libraries. Triggers on "gen", "genetic engineering", "sequence graph", "gen clone", "gen push", "gen pull", "gen branch", "gen merge", "plasmid design", "combinatorial library", "genome editing", "variant application", "VCF apply", "gfa", "genbank import", "synthesis export".
---

# Gen — Sequence Graph Version Control

Gen is both a **Python library** (`import gen`) and a **CLI** (`gen`). Use the Python API for everything that has bindings; fall back to the CLI only for operations without a Python equivalent.

## Core Approach

Write Python against the `gen` module directly. `Repository` methods return live `Sample` / `SequenceGraph` objects — never bare ids or strings — so chain calls and inspect objects instead of parsing text output. This is the primary way to drive Gen as an agent: it lets you compose multi-step workflows, hold state as objects, branch on results, and verify outcomes by asserting on returned objects instead of scraping stdout.

The `gen` CLI exists too and is a thin wrapper over the same engine for everything the Python bindings also cover. Reach for it only when the user explicitly wants shell commands, or for operations the Python bindings don't expose yet. Otherwise, write Python.

Start by identifying:

- **The workspace**: an existing `.gen` directory to open, or a fresh path to open (Gen initializes it automatically) — see [Setup](#setup).
- **The input artifacts**: FASTA, GenBank, GFA, VCF, GAF, a parts list / library CSV, or raw sequence strings.
- **The desired biological change**: replacement, insertion, deletion, variant application, combinatorial library expansion, subgraph extraction, or impact/translation analysis.
- **The coordinate system**: region strings are `"<path or annotation name>:<start>-<end>"`, 0-based and half-open along that named path — not GraphNode `sequence_start`/`sequence_end`, which are slice offsets into a stored `Node`'s sequence, not graph coordinates.
- **The risk level**: `gen` produces and inspects sequences, but primer thermodynamics, vendor constraints, off-target analysis, assembly overhang rules, and regulatory/safety review need domain tools or user confirmation — see [Guardrails](#guardrails).

## Setup

Install gen (pre-installed in BioClaw containers):

```bash
pip install gen
```

Verify:

```bash
gen --version
python3 -c "import gen; print(gen.version)"
```

Open or create a workspace (path is optional — defaults to CWD):

```python
import gen
repo = gen.Repository("path/to/.gen")
```

The `.gen` directory is initialized automatically on first open.

Batch multiple operations into one transaction:

```python
with repo.transaction():
    repo.import_fasta("reference.fasta")
    repo.import_gfa("graph.gfa")
```

## Object Model

| Type | What it is | Key members |
|---|---|---|
| `Repository` | Workspace handle; owns import/update/export/query/derive methods | `.db_path`, `.gen_dir`, `.transaction()`, all import/update/export methods |
| `Sample` | All sequence graphs produced by one import/update/derive call | list-like: index, iterate, `len()`; `.sample_name`, `.block_groups`, `.plot()` |
| `SequenceGraph` | One graph within a sample (a "block group") | `.name`, `.id`, `.sample_name`, `.collection_name`, `.plot()`, `.search()`, `.list_annotations()`, `.get_node_sequence()`, `.translate_annotation()`, `.subgraph()`, `.chunks()`, `.to_dict()`/`.to_networkx()`/`.to_rustworkx()` |
| `Annotation` | A stored or ad-hoc feature (gene, promoter, MCS, ...) | `.name`, `.id`, `.locus`, `.group`, `.track`, `.metadata`, `.segments` |
| `Locus` | A region within a graph (search hit, annotation span) | `.start()`/`.end()` → `Position`, `.slices` → `list[NodeSlice]`, `.strand` |
| `Position` | A single point in graph space | `.node`, `.offset` |
| `NodeSlice` | Part of a stored `Node` used by a graph | `.node`, `.start`, `.end`, `.strand` |
| `SequencePart` | A named sequence used to build a combinatorial library column | `.name`, `.sequence` |
| `GraphWidget` | Interactive plot returned by `.plot()`; also your headless verification tool | see [Verifying without a browser](#verifying-without-a-browser) |

`Repository` import/update methods generally return a `Sample`; `SequenceGraph`-level convenience methods (`subgraph`, `chunks`) return `SequenceGraph` / `list[SequenceGraph]` directly. Check return types before indexing into results.

## Python API (preferred)

Everything below has Python bindings. Write Python scripts, not shell commands.

### Import

```python
# FASTA — raw sequence (shallow=True skips building the full graph)
sample = repo.import_fasta("mycdna.fasta", sample="cdna_isoforms", shallow=False)

# GenBank — sequence + annotations load automatically
sample = repo.import_genbank("puc19.gbk", sample="wt")
sg = sample[0]
for ann in sg.list_annotations():
    print(ann.name, ann.locus)

# GFA — graph as source artifact
sample = repo.import_gfa("assembly.gfa", sample="assembly")

# Reference FASTA — marks the sample as a reference
repo.import_reference_fasta("reference.fa", reference="hg38", shallow=False)

# Combinatorial library from in-memory parts (see dedicated section below)
parts = [
    [gen.SequencePart("upstream", "AATTCGGATCCAAGCTT")],
    [
        gen.SequencePart("prom_a", "TTGACAATTAATCATCCGGCTCGTATAATGTGTGG"),
        gen.SequencePart("prom_b", "AATTGTGAGCGGATAACAATT"),
    ],
    [
        gen.SequencePart("gfp", "ATGAGTAAAGGAGAAGAACTTTTCACTGG"),
        gen.SequencePart("rfp", "ATGGCTTCCTCCGAAGACGTTATCAAAGAG"),
    ],
]
lib = repo.import_library("expression_cassette", parts)

# Combinatorial library from files (FASTA parts + CSV layout)
# parts: FASTA of named parts, library: CSV describing column layout
# repo.import_library_files(library_name, parts, library, sample=None, collection=None)
```

### Update (branch-friendly edits)

Every `update_with_*` takes a source `sample` and a `new_sample` (or `new_sample_name`) and returns the new `Sample` (or `list[Sample]` for `update_with_vcf`/`update_with_gaf`, one per resulting branch). The new sample shares the whole graph with the parent except at the edited region.

```python
# Replace a region with a literal sequence
sample_edit = repo.update_with_sequence(
    "GAATTCGGTCTCAAATGCATCATCATCATGCATTGAGACCAAGCTT",
    sample="wt",
    new_sample="gg_design",
    region_name="pUC19:395-452",
    no_reference_path_update=False,
)

# Apply VCF variants — returns list[Sample], one per sample column/branch
# reference= names the parent sample; genotype= (e.g. "1/1") fixes a specific GT;
# sample= selects a VCF sample column for genotype info.
result_samples = repo.update_with_vcf(
    "sequenced.vcf",
    reference="gg_design",
    sample="sequenced",
    genotype=None,
    in_place=False,
)
sg_vcf = result_samples[0][0]

# Insert via GFA walk
merged = repo.update_with_gfa("walk.gfa", sample="ref", new_sample="gfa_merged")

# GAF insertion: csv describes insertion flanks, parent_sample is the branch point
gaf_sample = repo.update_with_gaf(
    "reads.gaf", csv="insert_flanks.csv",
    sample="gaf_sample", parent_sample="ref",
)

# Swap region for combinatorial library
lib_result = repo.update_with_library(
    sample="ref",
    new_sample_name="lib_edit",
    path_name="m123:5-20",
    parts_list=[
        [gen.SequencePart("tag_a", "ATGATGATG"), gen.SequencePart("tag_b", "TGATGATGA")],
    ],
)

# Apply GenBank (useful for importing annotated parts)
repo.update_with_genbank("insert.gbk", sample="wt", create_missing=False)

# Update with FASTA
repo.update_with_fasta("insert.fa", sample="wt", new_sample="wt_insert", region_name="pUC19:395-452")
```

### Export

```python
repo.export_fasta("design.fasta", sample="gg_design")
repo.export_genbank("design.gbk", sample="gg_design")
repo.export_gfa("design.gfa", sample="gg_design", node_max=None)

# SequenceGraph-level export — exports the ENTIRE sample, not just this graph
sg.export_fasta("design.fasta")
sg.export_genbank("design.gbk")
sg.export_gfa("design.gfa", node_max=None)
```

### Query & Navigate

```python
all_samples = repo.get_samples()                           # list[Sample]
all_graphs = repo.get_sequence_graphs()                     # list[SequenceGraph]
sgs = repo.get_sequence_graphs_by_collection("my_project")  # list[SequenceGraph]

sg = repo.get_sequence_graph_by_id(sg_id)
node_seq = sg.get_node_sequence(node_key)

# Raw query execution (SQL-based access)
repo.execute(query)
repo.query(query)

# Sequence search
# Returns list[(SequenceGraph, list[Locus])] — one entry per graph with hits
# sequence_kind: "dna" (default), "exact" (case-sensitive raw, no IUPAC/RC),
#                "ssdna", or "protein"
hits = repo.search("GGTCTC", bgs=[sg], sequence_kind="dna")
loci = hits[0][1]
print(f"BsaI sites: {len(loci)}")

# Build search index for faster repeat searches on large graphs
repo.build_index(sequence_kind="dna", k=16, bgs=None)
repo.clear_index(bgs=None)

# SequenceGraph-level search (scoped to this graph)
sg_hits = sg.search("GGTCTC", sequence_kind="dna")

# Annotation listing
anns = sg.list_annotations()

# Graph export to network libraries
nx_g = sg.to_networkx()     # requires networkx
rx_g = sg.to_rustworkx()    # requires rustworkx
d = sg.to_dict()
```

### Derive & Partition

```python
# Extract a subgraph
sub = repo.derive_subgraph(sample="wt", new_sample="sub", region="pUC19:1-500", backbone=None)

# Break into chunks
chunks = repo.derive_chunks(
    sample="wt", new_sample="chunked", region="pUC19:1-500",
    chunk_size=200, backbone=None, breakpoints=None,
)

# SequenceGraph-level convenience methods (return SequenceGraph / list[SequenceGraph])
sub_sg = sg.subgraph("sub", start=0, end=500, backbone=None)
chunk_list = sg.chunks("chunked", chunk_size=200, breakpoints=None, backbone=None)

# Concatenate sequence graphs into one (stitch connects end→start in list order)
stitched = repo.stitch(bgs=chunks, new_sample="reassembled", new_region="pUC19.reassembled")

# Stitch multiple regions from one sample into a single new graph
repo.make_stitch(sample="wt", new_sample="spliced", regions=["chr1.2", "chr1.3"], new_region="spliced_chr1")
```

### Translate (DNA → Protein)

```python
# Translate a coding annotation — reads forward from start to first in-frame stop codon
# NOT bounded by end coordinate. Returns a protein SequenceGraph.
# region: resolves first as path name, then annotation name (in this graph).
#         Pass an Annotation object directly to disambiguate by id.
# frame: 0 (default), 1, or 2
# codon_table: 1 (standard, default), or any NCBI table number
protein_sg = sg.translate_annotation(region="lacZ", frame=0, codon_table=1)
```

### Verification & Plotting (headless)

`sample.plot()` pages through every graph (`next_page`/`prev_page`). `sg.plot()` shows one graph (page methods are no-ops).

```python
# Single-graph widget
widget = sg.plot(rows=None, cols=None, detail=None, colors=None)

# Sample widget (pages through all graphs)
sample_widget = sample.plot(rows=None, cols=None, colors=None)

# Inspect state
print(repr(widget))     # ASCII snapshot e.g. "[1/20] <name> ..."

# Navigation
widget.go_to(locus_or_position_or_annotation)  # jump to a Locus/Position/Annotation
widget.next_page() / widget.prev_page()         # switch graphs (Sample-backed only)
widget.zoom_in() / widget.zoom_out()
widget.scroll_left() / widget.scroll_right() / widget.scroll_up() / widget.scroll_down()

# Highlighting and annotations
widget.highlight_match(locus, color="cyan")
widget.clear_highlights()
widget.add_annotation(gen.Annotation(locus, "label"))
widget.list_annotations()
widget.clear_all_annotations()
widget.show_path()      # highlight the currently-diverging edited path
```

All mutators act in place and re-render; re-`repr()` to see the effect. This is the preferred way for an agent to confirm plot contents without a browser.

### Transactions

Batch multiple operations atomically:

```python
with repo.transaction():
    repo.import_fasta("reference.fasta")
    repo.import_gfa("graph.gfa")
    repo.update_with_sequence("ATGC", sample="ref", new_sample="edited", region_name="chr1:100-104")
```

### Graph export interop

```python
import networkx as nx
nx_graph = sg.to_networkx()          # DiGraph

import rustworkx as rx
rx_graph = sg.to_rustworkx()         # PyDiGraph
```

Both require the corresponding package installed; catch `ImportError` if optional.

## CLI-Only Operations

These have no Python binding — use the `gen` CLI directly:

### Repository initialization

```bash
gen init
```

```bash
# Clone a remote GenHub repository
gen clone <url>
```

### Version Control (Branching & History)

```bash
# List/create/switch branches
gen branch --list
gen branch --create <name>
gen branch --checkout <name>
gen branch --delete <name>

# Merge a branch into the current one
gen merge <branch>

# Navigate history
gen operations              # view operation log
gen checkout <hash>         # migrate DB to a specific operation
gen reset <hash>            # reset current branch to a previous operation
gen apply <hash>            # apply an operation to the current branch

# List samples and graphs in current collection
gen list-samples
gen list-graphs
gen get-sequence
```

### Remote Sync

```bash
# Add/list/remove remotes
gen remote add <name> <url>
gen remote list
gen remote remove <name>
gen remote set-default <name>

# Push/pull
gen push --remote <name>
gen pull --remote <name>
```

### Patches

```bash
# Create a patch from an operation range
gen patch-create -n <name> <operation-range>

# Apply a patch file
gen patch-apply <file>

# View patch as dot format
gen patch-view <file>
```

### Diff

```bash
# GFA diff between two samples
gen diff --sample1 <a> --sample2 <b> --gfa <out>

# View diff of operations and render consolidated graph
gen view-diff <from> [<to>]
```

### Annotations (CLI-only forms)

```bash
# Add annotation without importing intervals
gen add-annotation -n <name> -s <sample> <region>

# Add annotation from file
gen add-annotation-file <path> [--format gff3|bed|genbank]

# Convert annotation coordinates between two samples
gen propagate-annotations --from-sample <a> --to-sample <b> --gff <in> --output-gff <out>
```

### Utilities

```bash
# Attach files as an operation
gen add-file <files...>

# Transform CSV to GAF format
gen transform --format-csv-for-gaf <file>

# Coordinate translation into graph space
gen translate --bed|--gff <file> --sample <s>
gen add-reference-aliases --reference-name <n> ...

# Interactive TUI explorer (sg.plot() covers the headless case)
gen view [<graph>] [--full]

# Configure defaults
gen defaults --database <db> --collection <name>

# Search index management
gen build-index
gen clear-index

# Sequence search from CLI
gen search <sequence>
```

## Region / Path Syntax

All `region_name=`, `path_name=`, `region=` args use the same format:

```
<path or annotation name>:<start>-<end>
```

0-based, half-open along that named path (e.g. `"pUC19:395-452"`, `"m123:5-15"`). The name resolves first against a named path in the graph, then against an annotation name. This is unrelated to `NodeSlice`/`GraphNode` `sequence_start`/`sequence_end`, which slice a stored `Node`'s sequence and are not graph coordinates.

## Combinatorial Libraries

`import_library()` / `update_with_library()` take a `parts_list`: a list of columns, each column a list of `gen.SequencePart(name, sequence)` alternatives. The resulting graph has one path per combination:

```python
parts_list = [
    [gen.SequencePart("upstream", "AATTCGGATCCAAGCTT")],
    [
        gen.SequencePart("pTrc", "TTGACAATTAATCATCCGGCTCGTATAATGTGTGG"),
        gen.SequencePart("pLac", "AATTGTGAGCGGATAACAATT"),
    ],
    [
        gen.SequencePart("gfp", "ATGAGTAAAGGAGAAGAACTTTTCACTGG"),
        gen.SequencePart("rfp", "ATGGCTTCCTCCGAAGACGTTATCAAAGAG"),
    ],
]
cassette_sg = repo.import_library("expression-cassette", parts_list)
```

Single-option columns act as fixed flanking sequence. To swap a region of an *existing* sample with a library instead of building a fresh graph, use `update_with_library()`:

```python
lib_updated = repo.update_with_library(
    sample="ref",
    new_sample_name="lib_edit",
    path_name="m123:5-20",
    parts_list=[
        [gen.SequencePart("tag_a", "ATGATGATG"), gen.SequencePart("tag_b", "TGATGATGA")],
    ],
)
```

For file-based parts: `import_library_files(name, parts, library, ...)` where `parts` is a FASTA of named sequences and `library` is a CSV describing the column layout.

## Workflow Patterns

### Full plasmid design round-trip (Python + CLI)

```python
import gen
repo = gen.Repository("myproject/.gen")

# 1. Import backbone
repo.import_genbank("puc19.gbk", sample="wt")

# 2. Replace MCS region with custom insert
repo.update_with_sequence(
    "GAATTCGGTCTC...AGCTT",
    sample="wt",
    new_sample="final_design",
    region_name="pUC19:395-452",
)

# 3. Verify insert
sg = repo.get_sequence_graphs_by_collection()[0]
hits = sg.search("GGTCTC")
print(f"BsaI sites: {len(hits)}")

# 4. Export for synthesis
repo.export_genbank("final_design.gbk", sample="final_design")
```

```bash
# 5. Commit the design to version control
gen branch --create final_design
gen push --remote origin
```

### Branching experimental variants

```python
# Create several variants from the same parent
a = repo.update_with_sequence("ATGC...", sample="wt", new_sample="var_a", region_name="geneX:10-50")
b = repo.update_with_sequence("GGCC...", sample="wt", new_sample="var_b", region_name="geneX:10-50")
```

```bash
# List all branches
gen branch --list

# Diff two variants
gen diff --sample1 var_a --sample2 var_b --gfa var_diff.gfa
```

### Clone → edit → push (remote workflow)

```bash
# Clone a remote repo
gen clone https://genhub.example.com/plasmids/myproject
```

```python
import gen
repo = gen.Repository("myproject/.gen")

# Edit
repo.import_genbank("new_insert.gbk", sample="existing")
repo.update_with_genbank("new_insert.gbk", sample="existing")
```

```bash
# Push changes upstream
gen push --remote origin
```

### Combinatorial library design

```python
import gen
repo = gen.Repository("parts_lib/.gen")

# Define promoter × gene combinations
parts = [
    [gen.SequencePart("up", "AATTCGGATCCAAGCTT")],
    [
        gen.SequencePart("pTrc", "TTGACAATTAATCATCCGGCTCGTATAATGTGTGG"),
        gen.SequencePart("pLac", "AATTGTGAGCGGATAACAATT"),
        gen.SequencePart("pBad", "AATGTATATACCCTGTTTTTGTGTG"),
    ],
    [
        gen.SequencePart("gfp", "ATGAGTAAAGGAGAAGAACTTTTCACTGG"),
        gen.SequencePart("rfp", "ATGGCTTCCTCCGAAGACGTTATCAAAGAG"),
    ],
    [gen.SequencePart("down", "AAGCTTGGATCCGAATTC")],
]
lib = repo.import_library("prom_gene_lib", parts)
print(f"Library combinations: {len(lib)}")

# Export each variant for synthesis
repo.export_genbank("library_variants.gbk", sample="prom_gene_lib")
```

## Guardrails

Do not pretend `gen` alone predicts functional impact. For impact predictions, combine `gen` outputs with explicit biological checks:

- Use `sg.translate_annotation(region=..., frame=..., codon_table=...)` when ORFs, frames, start/stop codons, or peptide changes matter — it returns a protein `SequenceGraph`, so inspect its sequence rather than eyeballing codons by hand.
- Inspect annotations after GenBank imports/updates (`sg.list_annotations()`) and mention whether feature coordinates may need propagation or manual review.
- Check junction sequences for cloning scars, restriction sites, homology arms, overhangs, or unwanted motifs — use `repo.search()`/`sg.search()` rather than visual inspection.
- For primer ordering, derive candidate binding regions from exported or extracted sequence, then state plainly that final primer Tm, secondary structure, dimers, off-targets, vendor limits, and assembly chemistry must be checked with appropriate primer-design tools — Gen does not do this.
- For synthesis orders, note that the user must also verify with domain tools.

Avoid giving operational assistance for unsafe or disallowed biological engineering. If a request involves pathogenicity, toxin expression, evading detection, or harmful organism engineering, refuse that portion and offer benign sequence-management help instead.
