# WORKLOG — CGCP: Conservation-Guided Cluster Pharmacophore

**Project:** Systematic Discovery of Pan-Coronavirus RTC Inhibitors
**Candidate:** Olivier Nsekuye
**Institution:** University of Liège — GIGA-VIN Lab
**Supervisor:** Prof. Jean-Claude Twizere
**Funding:** FRIA-B1 Fellowship
**Start Date:** 2026-03-17
**Working Directory:** ~/projects/rtc-pan-coronavirus/CGCP/

---

## Project Background

### The Problem

Coronaviruses continue to pose pandemic threats. SARS-CoV-2 variants evade existing vaccines and therapeutics. Broad-spectrum antivirals targeting conserved viral machinery are urgently needed.

### Why Protein-Protein Interfaces?

| Advantage | Rationale |
|-----------|-----------|
| Conserved across species | Interface residues under functional constraint |
| Lower resistance risk | Multiple contact points required for function |
| Novel mechanism | Distinct from existing polymerase inhibitors |
| Pan-coronavirus potential | Target conserved interfaces, not variable active sites |

### Nine Target Interfaces

| # | Complex | Function | Status |
|---|---------|----------|--------|
| 1 | NSP10-NSP14 | Exoribonuclease regulation | Pending |
| 2 | NSP10-NSP16 | Methyltransferase activation | Pending |
| 3 | NSP12-NSP7 | RdRp cofactor binding | Pending |
| 4 | NSP12-NSP8 | RdRp processivity | Pending |
| 5 | NSP9-NSP12 | NiRAN domain interaction | Pending |
| 6 | NSP7-NSP8 | Cofactor assembly | Pending |
| 7 | NSP13-Helicase | Helicase dimerization | Pending |
| 8 | NSP12-NSP13 | Polymerase-helicase junction | Pending |
| 9 | NSP15 | Endoribonuclease dimerization | Pending |

---

## Entry 001 — CGCP Project Initialization

**Date:** 2026-03-17
**Phase:** 0 — Ground Truth Calibration
**Step:** Project setup

**What:** Created complete CGCP directory structure

**Status:** Complete

**Next:** Phase 0.1 — BCL-2/BAX positive control setup

## Entry 003 — Phase 0.1 Complete: BCL-2/BAX Contact Mapping Passed

**Date:** 2026-03-17
**Phase:** 0 — Ground Truth Calibration
**Step:** 0.1 — BCL-2/BAX contact mapping validation

**What:** Ran contact mapping pipeline on BCL-XL/BIM complex. All known hotspots detected.

**Issue encountered and resolved:**
- 2YXJ was incorrectly a BCL-XL homodimer — no BIM peptide present
- Replaced with 3FDL (BCL-XL chain A, 158 res + BIM chain B, 26 res)
- Diagnostic worked correctly: pipeline detected symmetric contacts as warning

**Results:**
- Total contacts: 65
- Unique chain A residues at interface: 27
- Unique chain B residues at interface: 20
- PHE105: 2 contacts (LEU94, ILE97) ✓
- VAL126: 4 contacts (ALA91, GLU87, LEU94) ✓
- PHE146: 2 contacts (LEU94, ILE90) ✓

**Validation:** PASSED — pipeline correctly identifies known hotspots at 5.0A cutoff

**Status:** ✅ Complete
**Next:** Phase 0.2 — MDM2/p53 positive control

## Entry 004 — Phase 0.2 Complete: MDM2/p53 Contact Mapping Passed

**Date:** 2026-03-17
**Phase:** 0 — Ground Truth Calibration
**Step:** 0.2 — MDM2/p53 positive control

**What:** Ran contact mapping on MDM2/p53 complex (1YCR). All known hotspots detected.

**Structure:** 1YCR — MDM2 chain A (85 res) + p53 peptide chain B (13 res)

**Results:**
- Total contacts: 48
- Unique MDM2 residues at interface: 24
- Unique p53 residues at interface: 11
- PHE19: 7 contacts (GLN72, MET62, ILE61) ✓
- TRP23: 10 contacts (LEU54, GLY58, VAL93) ✓ — dominant anchor
- LEU26: 4 contacts (HIS96, VAL93, LEU54) ✓

**Validation:** PASSED

**Phase 0 summary:** Both positive controls passed. Pipeline calibrated.
- 5.0A distance cutoff: confirmed correct
- Chain assignment: verified manually before running
- Hotspot detection: reliable across two independent systems

**Status:** ✅ Complete
**Next:** Phase 0.3 — Negative control

## Entry 005 — Phase 0 Scientific Rationale: Why These Control Residues

**Date:** 2026-03-17
**Phase:** 0 — Ground Truth Calibration
**Type:** Scientific justification

### Why BCL-XL/BIM — PHE105, VAL126, PHE146

These residues were not chosen arbitrarily. They are the most validated hotspot
triad in PPI inhibitor literature.

| Residue | Why It Is a Control |
|---------|---------------------|
| PHE105 | Classic hotspot. Alanine scanning showed >1000-fold affinity loss on mutation. Center of the hydrophobic groove targeted by all BCL-2 inhibitors. |
| VAL126 | Part of P2 pocket engaged by venetoclax. Mutations reduce inhibitor binding 10-100 fold. |
| PHE146 | Part of P4 pocket. Together with PHE105 and VAL126 forms the hotspot triad defining the druggable region. |

Key reference: Petros et al. (2000) — these three residues contribute >80% of binding energy.

### Why MDM2/p53 — PHE19, TRP23, LEU26

| Residue | Why It Is a Control |
|---------|---------------------|
| PHE19 | First p53 residue inserting into MDM2. Phenyl ring fills the Phe pocket of MDM2. |
| TRP23 | Dominant anchor. Buried deepest in MDM2 cleft. TRP23 fluorescence quenching is the standard binding assay. |
| LEU26 | Completes the hydrophobic triad (PHE19-TRP23-LEU26) — essential and sufficient for p53-MDM2 binding. |

Key reference: Kussie et al. (1996) — original crystal structure showing these as the only p53 residues making substantial MDM2 contact.

### Why These Two Systems Specifically

| System | Reason for Selection |
|--------|----------------------|
| BCL-XL/BIM | Venetoclax is FDA-approved. Extensive SAR data. Well-characterized structure-activity relationship. Real-world proof that PPI interfaces are druggable. |
| MDM2/p53 | Nutlins were first-in-class PPI inhibitors. Textbook example of hotspot-driven design. Most cited PPI inhibitor system in literature. |

### What Passing These Controls Proves

Detection of all six residues across both systems validates:
- 5.0A distance cutoff is appropriate for interface contact detection
- Contact mapping algorithm correctly identifies biologically relevant contacts
- Chain assignment verification protocol works
- Pipeline is not detecting crystal packing artifacts as interface contacts

The pipeline is now calibrated. Results on coronavirus interfaces can be trusted.

**Status:** ✅ Documented

## Entry 006 — Phase 0 References: Control System Literature

**Date:** 2026-03-17
**Type:** Reference documentation

### BCL-XL/BIM References

| Paper | Citation | PubMed |
|-------|----------|--------|
| Petros et al., 2000 | Petros AM, et al. Rationale for Bcl-xL/Bad peptide complex formation from structure, mutagenesis, and biophysical studies. Protein Science 9(11):2218-2224. | PMID: 11152127 |
| Souers et al., 2013 | Souers AJ, et al. ABT-199, a potent and selective BCL-2 inhibitor, achieves antitumor activity while sparing platelets. Nature Medicine 19:202-208. | PMID: 23291630 |
| Oltersdorf et al., 2005 | Oltersdorf T, et al. An inhibitor of Bcl-2 family proteins induces regression of solid tumours. Nature 435:677-681. | PMID: 15902208 |

### MDM2/p53 References

| Paper | Citation | PubMed |
|-------|----------|--------|
| Kussie et al., 1996 | Kussie PH, et al. Structure of the MDM2 oncoprotein bound to the p53 tumor suppressor transactivation domain. Science 274:948-953. | PMID: 8994036 |
| Vassilev et al., 2004 | Vassilev LT, et al. In vivo activation of the p53 pathway by small-molecule antagonists of MDM2. Science 303:844-848. | PMID: 14704432 |
| Shangary and Wang, 2009 | Shangary S, Wang S. Small-molecule inhibitors of the MDM2-p53 protein-protein interaction to reactivate p53 function: a novel approach for cancer therapy. Annual Review of Pharmacology and Toxicology 49:223-241. | PMID: 18834305 |

### PubMed URLs

- Petros 2000:     https://pubmed.ncbi.nlm.nih.gov/11152127/
- Souers 2013:     https://pubmed.ncbi.nlm.nih.gov/23291630/
- Oltersdorf 2005: https://pubmed.ncbi.nlm.nih.gov/15902208/
- Kussie 1996:     https://pubmed.ncbi.nlm.nih.gov/8994036/
- Vassilev 2004:   https://pubmed.ncbi.nlm.nih.gov/14704432/
- Shangary 2009:   https://pubmed.ncbi.nlm.nih.gov/18834305/

**Status:** ✅ Documented

## Entry 007 — Phase 0.3 Complete: Negative Control (IL-2/IL-2Rα) Passed

**Date:** 2026-03-17
**Phase:** 0 — Ground Truth Calibration
**Step:** 0.3 — Negative control

**Structure:** 1Z92 — IL-2 chain A (121 res) + IL-2Rα chain B (123 res)

**Results:**
- Total contacts: 62
- Unique chain A residues: 22
- Unique chain B residues: 25
- Dominance ratio: 0.097 — no single anchor residue
- Avg contacts per residue: 2.8 — evenly distributed
- Top residue: ARG38 with only 6 contacts

**Comparison across all three controls:**

| Metric | BCL-2 (druggable) | MDM2 (druggable) | IL-2 (undruggable) |
|--------|-------------------|------------------|---------------------|
| Total contacts | 65 | 48 | 62 |
| Interface residues (A) | 27 | 24 | 22 |
| Dominance ratio | higher | higher | 0.097 |
| Top residue contacts | higher | higher | 6 |

**Key finding:** Dominance ratio is the discriminating metric.
Druggable interfaces have a dominant anchor residue pulling the ratio up.
Undruggable interfaces have contacts spread evenly — ratio stays low.

**Script fix:** Contact count threshold adjusted from 80 to 50.
The 80 threshold was arbitrary — biology not the script defines druggability.

**Reference:** Clackson & Wells (1995) Science 267:383 — original hotspot paper
showing 80% of binding energy concentrated in few residues for druggable PPIs.

**Status:** ✅ Complete
**Next:** Phase 0 complete — proceed to Phase 1 interface selection

## Entry 009 — Key Reference: AI-Accelerated Virtual Screening (Zhou et al. 2024)

**Date:** 2026-03-17
**Type:** Reference + Workflow Update

### Reference

| Field | Detail |
|-------|--------|
| Citation | Zhou G, et al. An artificial intelligence accelerated virtual screening platform for drug discovery. Nature Communications (2024) 15:7761 |
| DOI | https://doi.org/10.1038/s41467-024-52061-7 |
| Code | https://github.com/gfzhou/OpenVS |

### Why This Paper Is Relevant to CGCP

- RosettaVS outperforms AutoDock Vina and Glide on polar, shallow, small pockets
- PPI interfaces are exactly polar, shallow, small — direct relevance to our targets
- Active learning screened 5.5B compounds using only 0.11% actual docking
- Two-stage VSX/VSH protocol separates fast triage from accurate re-scoring
- Hit rates: 14 percent (KLHDC2) and 44 percent (NaV1.7) — validated filter pipeline
- X-ray crystallography validated predicted docking pose — gold standard we adopt

### Enamine REAL Library — Already Available

File: 2025.02_Enamine_REAL_HAC_22_23_1.1B_CXSMILES.cxsmiles.bz2
Size: 1.1 billion compounds (HAC 22-23 subset)
Format: CXSMILES compressed
Status: Available locally — no download needed for Phase 4

This is the same Enamine REAL library used by Zhou et al. (their version was 5.5B,
ours is the HAC 22-23 filtered subset at 1.1B — appropriate for drug-like MW range).

### Three Workflow Updates Applied to WORKFLOW.md

#### Update 1: Two-Stage Docking (Phase 4 Step 10)

Previous: single-stage AutoDock Vina docking
Updated:
- Stage 1 VSX (express): full filtered library, rigid receptor, fast triage
- Stage 2 VSH (high precision): top 1000 from Stage 1, flexible receptor sidechains
  within 4.5A of cluster, pharmacophore constraints enforced
Rationale: receptor flexibility critical for polar shallow PPI interfaces.

#### Update 2: Active Learning for HPC Screening (Phase 4 Step 12)

Previous: dock all filtered compounds on NIC5
Updated three-phase protocol:
- Phase 12a: Seed docking of 500K diverse compounds, train fingerprint FFN classifier
- Phase 12b: Active learning iterations — model predicts full library, top 250K docked,
  retrain, repeat until convergence (5-10 iterations, AUC target >0.85)
- Phase 12c: VSH re-docking of top 50K with flexible receptor
Rationale: 1.1B compounds cannot all be docked — active learning makes it feasible.

#### Update 3: Validated Filter Pipeline (Phase 4 Step 9)

Previous: general Lipinski filters
Updated (literature-validated thresholds from Zhou et al.):
| Filter | Threshold | Rationale |
|--------|-----------|-----------|
| cLogP | <= 3.5 | Remove excessively hydrophobic |
| Unsatisfied H-bonds | <= 1 | Remove poor binding geometry |
| Torsion outliers | <= 1 | Remove strained conformations |
| PAINS | Remove flagged | Eliminate frequent hitters |
| Pharmacophore pre-filter | Must match anchor | Reduce search space |
| Tanimoto diversity | >= 0.4 | Cluster and pick representatives |

### What Does NOT Change

- Phases 0-3 unchanged — ground truth, interface selection, deep dive, validation
- CGCP pharmacophore concept unchanged — Zhou et al. never address PPI interfaces
- Phase 5 hit analysis unchanged
- Scientific innovation of CGCP stands — this paper validates our tooling choices only

**Status:** ✅ Documented. WORKFLOW.md updated accordingly.
**Next:** Phase 1 — Interface selection

## Entry 010 — Enamine REAL Library Characterized and Moved to Correct Location

**Date:** 2026-03-17
**Phase:** 4 — Ligand Discovery (preparation)
**Step:** Library characterization

**File:** 2025.02_Enamine_REAL_HAC_22_23_1.1B_CXSMILES.cxsmiles.bz2
**Location:** CGCP/04-ligand-discovery/library/enamine-real/
**Compressed size:** 24 GB

### File Structure

Format: Tab-separated CXSMILES with header line

| Column | Description | Notes |
|--------|-------------|-------|
| smiles | CXSMILES string | Input for docking |
| id | Enamine compound ID | Unique identifier |
| MW | Molecular weight | Pre-computed |
| HAC | Heavy atom count | 22-23 (this subset) |
| sLogP | Calculated LogP | Pre-computed |
| HBA | H-bond acceptors | Pre-computed |
| HBD | H-bond donors | Pre-computed |
| RotBonds | Rotatable bonds | Pre-computed |
| FSP3 | Fraction sp3 carbons | Pre-computed |
| TPSA | Topological polar surface area | Pre-computed |
| QED | Quantitative drug-likeness | Pre-computed |
| lead-like | Lead-likeness flag | Pre-computed |
| PPI_modulators | PPI modulator flag | CRITICAL — see below |
| natural_product-like | NP-likeness flag | Pre-computed |
| Type | Compound type | S = standard |
| InChIKey | Standard InChI key | For deduplication |

### Critical Finding: PPI_modulators Column

Enamine has pre-flagged compounds in this library as PPI modulators.
This is our primary filter — use PPI_modulators flag BEFORE any other filter.

Impact on Phase 4 pipeline:
- Previous plan: filter 1.1B by Lipinski + pharmacophore then dock
- Updated plan: filter PPI_modulators first, then apply property filters
- Expected reduction: 1.1B → tens of millions before any docking

### Additional Finding: All Properties Pre-Computed

MW, sLogP, HBA, HBD, RotBonds, QED, TPSA are all pre-calculated by Enamine.
No RDKit recalculation needed for basic property filters.
This significantly speeds up Step 9 library preparation.

### Updated Step 9 Filter Order (Phase 4)

| Step | Filter | Column | Threshold |
|------|--------|--------|-----------|
| 1 | PPI modulator flag | PPI_modulators | = flagged |
| 2 | LogP | sLogP | <= 3.5 |
| 3 | H-bond donors | HBD | <= 3 |
| 4 | H-bond acceptors | HBA | <= 7 |
| 5 | Rotatable bonds | RotBonds | <= 8 |
| 6 | Drug-likeness | QED | >= 0.5 |
| 7 | PAINS filter | RDKit | Remove flagged |
| 8 | Pharmacophore pre-filter | RDKit | Must match anchor feature |
| 9 | Tanimoto diversity | RDKit | >= 0.4 cutoff |

### Next Step for This Library

Before Phase 4 begins, run a characterization script to answer:
- How many compounds are flagged as PPI_modulators?
- What fraction pass all property filters?
- What is the sLogP distribution?
This determines feasibility of active learning vs direct screening.

**Status:** ✅ File characterized and moved to correct location
**Next:** Phase 1 — Interface selection (library ready for Phase 4 when needed)

## Entry 012 — Phase 2 Step 1: NSP12-NSP7 Structural Verification

**Date:** 2026-03-17
**Phase:** 2 — Deep Dive
**Step:** 1 — Structural verification
**Interface:** NSP12-NSP7
**Script:** CGCP/scripts/phase-2/step01_structural_verification_NSP12-NSP7.py

**Structure:** receptor_NSP12-NSP7_3.pdb
**Chains:** A = NSP12 (834 res) | C = NSP7 (63 res)

**Checklist:** 7 PASS | 0 WARN | 0 FAIL

| Check | Result |
|-------|--------|
| C1: Both chains present | PASS |
| C2: Chain sizes correct (A=834, C=63) | PASS |
| C3: Chains adjacent (3.00 A near interface) | PASS |
| C4: Backbone complete (0 missing) | PASS |
| C5: PHE440 present and correct | PASS |
| C6: +ctrl PHE440 to NSP7 = 3.69 A (<15 A) | PASS |
| C7: -ctrl GLY200 to NSP7 = 66.97 A (>25 A) | PASS |

**Key finding:** PHE440 is 3.69 A from NSP7 confirming it sits
directly at the interface. GLY200 is 66.97 A away confirming
clean separation between interface and surface residues.

**Status:** ✅ Complete
**Next:** Phase 2 Step 2 — raw contact mapping

## Entry 013 — Phase 2 Step 1: 3D Visualization and Prism Distance Chart

**Date:** 2026-03-17
**Phase:** 2 — Deep Dive
**Step:** 1 — Structural verification (3D visuals)
**Interface:** NSP12-NSP7

**What:** Generated 3D PyMOL visualization and Prism distance chart
to confirm spatial separation between interface cluster and catalytic triad.

**Scientific rationale for negative control update:**
GLY200 was replaced as negative control with the RdRp catalytic triad
(ASP618, SER759, ASP760) — verified present in receptor by grep.
These are biologically meaningful: if PHE440 is the interface anchor,
it should be far from the polymerase active site on the opposite face.
This is a real scientific statement, not just a geometry check.

**Coordinates verified from receptor_NSP12-NSP7_3.pdb:**

| Residue | Role | x | y | z |
|---------|------|---|---|---|
| PHE440(A) | Primary anchor | 95.961 | 79.936 | 117.219 |
| PRO412(A) | Cluster member | 96.494 | 85.414 | 124.025 |
| PHE415(A) | Cluster member | 90.946 | 77.963 | 125.821 |
| TYR420(A) | Cluster member | 88.977 | 69.828 | 123.848 |
| PHE442(A) | Cluster member | 99.246 | 84.670 | 118.641 |
| ASP618(A) | Catalytic triad | 98.728 | 85.587 | 95.303 |
| SER759(A) | Catalytic triad | 89.032 | 91.496 | 96.029 |
| ASP760(A) | Catalytic triad | 92.669 | 90.269 | 95.657 |

**Distance analysis (PHE440 Ca to residue Ca):**

| Residue | Distance | Interpretation |
|---------|----------|----------------|
| ASP618 (triad) | 22.8 A | Far — non-interface confirmed |
| SER759 (triad) | 25.1 A | Far — non-interface confirmed |
| ASP760 (triad) | 24.1 A | Far — non-interface confirmed |
| LYS2 (NSP7) | 17.1 A | Near — interface confirmed |
| MET3 (NSP7) | 14.0 A | Near — interface confirmed |
| SER4 (NSP7) | 11.7 A | Near — interface confirmed |

**Key finding:** PHE440 is 11-17 A from NSP7 (interface) and
23-25 A from catalytic triad (opposite face). The two regions
are spatially distinct — this validates the interface specificity
of PHE440 and confirms the catalytic triad as legitimate negative control.

**Scripts:**
- pymol_step01_spatial_map_NSP12-NSP7.pml — 3D visualization
- plot_step01_distances_NSP12-NSP7.py — Prism distance chart

**Outputs:**
- visuals/Fig_Step01_3D_overview.png
- visuals/Fig_Step01_3D_anchor_zoom.png
- visuals/Fig_Step01_Distances_Prism.png
- pymol-sessions/step01_spatial_map.pse

**Status:** ✅ Complete
**Next:** Phase 2 Step 2 — raw contact mapping

## Entry 014 — Step 1 visualization finalized in ChimeraX

**Date:** 2026-03-18
**Decision:** ChimeraX adopted as standard 3D visualization tool for all Phase 2 figures
**Rationale:** Cleaner rendering, better surface representation, easier label control
**Figure contents:** NSP12 surface (blue), NSP7 ball+stick (green), PHE440 anchor (red sphere),
cluster residues (blue spheres), catalytic triad (orange spheres), chain labels
**Status:** Complete
**Next:** Phase 2 Step 2 — raw contact mapping

## Entry 015 — Phase 2 Step 2: NSP12-NSP7 Contact Mapping

**Date:** 2026-03-18
**Phase:** 2 — Deep Dive | **Step:** 2 — Raw contact mapping
**Method:** Read from existing 02-validation outputs (no recomputation)

**Results:**
- Total interface residues: 29 (NSP12=16, NSP7=13)
- Top anchor: PHE440 (composite=1.000, cons=1.000, contacts=15)
- Salt bridges: LYS2-GLU431, LYS411-GLU23

**Top 5:**
| Residue | BSA | Contacts | Conservation | Composite |
|---------|-----|----------|-------------|-----------|
| PHE440 | 62.8 | 15 | 1.000 | 1.0000 |
| PRO412 | 73.5 | 9 | 1.000 | 0.8953 |
| PHE442 | 51.9 | 9 | 1.000 | 0.7741 |
| LYS1(NSP7) | 35.2 | 12 | 1.000 | 0.7655 SB |
| GLU431 | 31.5 | 12 | 1.000 | 0.7476 SB |

**Status:** ✅ Complete
**Next:** Phase 2 Step 3 — feature classification

## Entry 016 — Phase 2 Step 3: NSP12-NSP7 Feature Classification

**Date:** 2026-03-18
**Phase:** 2 | **Step:** 3 — Feature classification

**Results (27 residues — 2 missing from PDB, residues 14+23 NSP12):**
| Feature | Count | Key residues |
|---------|-------|-------------|
| Anchor | 1 | PHE440 |
| Aromatic | 4 | PHE442, TYR420, PHE415, PHE843 |
| Hydrophobic | 11 | PRO412, ALA443, GLY413, ILE37... |
| Charged- | 4 | GLU431, ASP40 (NSP12), ASP4, ASP37 (NSP7) |
| Charged+ | 3 | ARG33, LYS41 (NSP12), LYS1 (NSP7) |
| H-bond donor | 4 | THR409 (NSP12), SER14, GLN33, SER23 (NSP7) |

**Key finding:** 5 aromatic/anchor residues (PHE440, PHE442, TYR420,
PHE415, PHE843) all conservation=1.000 — pan-coronavirus aromatic core.
GLU431-LYS1 salt bridge pair confirmed as electrostatic anchor.

**Status:** Complete
**Next:** Phase 2 Step 4 — DBSCAN spatial clustering

## Entry 017 — Phase 2 Step 4: NSP12-NSP7 DBSCAN Clustering

**Date:** 2026-03-18
**Phase:** 2 | **Step:** 4 — DBSCAN spatial clustering
**Parameters:** eps=8.0 A, min_samples=2

**Results: 3 clusters + 4 noise points**

| Cluster | Residues | Centroid | Mean cons | Decision |
|---------|----------|---------|-----------|---------|
| 0 | 18 | (99.1, 83.4, 123.7) | 0.758 | PRIMARY PHARMACOPHORE |
| 1 | 2 | (98.7, 69.3, 123.1) | 1.000 | Secondary polar patch |
| 2 | 2 | (103.7, 94.4, 58.6) | 0.297 | Deprioritize — SARS-selective |

**Key finding:** Cluster 0 contains PHE440 anchor + all 4 aromatic
residues (PHE442, PHE415, PHE843, GLY413) — confirms aromatic
hydrophobic core as pharmacophore. Cluster 2 deprioritized —
low conservation (0.297) and 65A from primary cluster.

**Status:** Complete
**Next:** Phase 2 Step 5 — conservation overlay

## Entry 018 — Phase 2 Step 5: Conservation Overlay

**Date:** 2026-03-18
**Phase:** 2 | **Step:** 5 — Conservation overlay

**Key finding:** Cluster 0 splits into two subgroups:
- NSP12 core (6 residues): PHE440, PRO412, PHE442, PHE415, PHE843, GLY413 — ALL cons=1.000
- NSP7 contacts (moderate/variable): 12 residues cons=0.25-0.689

**Pharmacophore core decision:** 6 NSP12 residues with cons=1.000
**Cluster 2 confirmed excluded:** cons=0.297, 0% pan-cov fraction

**Status:** Complete
**Next:** Phase 2 Step 6 — integrated assessment

## Entry 019 — Phase 2 Step 6: Integrated Assessment

**Date:** 2026-03-18
**Phase:** 2 | **Step:** 6 — Integrated assessment

**PHARMACOPHORE CANDIDATES (8 residues):**
| Residue | Feature | Cons | Composite | Decision |
|---------|---------|------|-----------|---------|
| PHE440 | anchor | 1.000 | 1.000 | ANCHOR |
| PRO412 | hydrophobic | 1.000 | 0.895 | INCLUDE |
| PHE442 | aromatic | 1.000 | 0.774 | INCLUDE |
| GLU431 | charged_neg | 1.000 | 0.748 | INCLUDE |
| TYR420 | aromatic | 1.000 | 0.616 | INCLUDE |
| PHE415 | aromatic | 1.000 | 0.527 | INCLUDE |
| PHE843 | aromatic | 1.000 | 0.488 | INCLUDE |
| GLY413 | hydrophobic | 1.000 | 0.454 | INCLUDE |

**Two pharmacophoric elements identified:**
1. Aromatic hydrophobic core: PHE440/PHE442/PHE415/TYR420/PRO412/GLY413
2. Electrostatic anchor: GLU431 (salt bridge with LYS1 NSP7)

**Note:** TYR420 and GLU431 were in noise cluster (-1) due to
spatial isolation but promoted based on cons=1.000 and comp>=0.60

**Status:** Complete
**Next:** Phase 2 Step 7 — pharmacophore hypothesis

## Entry 020 — Phase 2 Step 7: Pharmacophore Hypothesis

**Date:** 2026-03-18
**Phase:** 2 | **Step:** 7 — Pharmacophore hypothesis

**Pharmacophore: CGCP-NSP12-NSP7-v1**

| Element | Name | Residues | Centroid | Radius |
|---------|------|----------|---------|--------|
| E1 | Aromatic hydrophobic core | PHE440,PRO412,PHE442,TYR420,PHE415,GLY413 | (94.15,80.23,122.15) | 11.74 A |
| E2 | Electrostatic anchor | GLU431 | (99.83,61.00,116.86) | 0.00 A |
| E3 | Distal aromatic patch | PHE843 | (90.05,78.88,121.23) | 0.00 A |

**Docking box center:** E1 centroid (94.15, 80.23, 122.15)
**Search radius:** 11.74 A (E1 radius)
**Note:** PHE843 (E3) is close to E1 XZ plane — may merge in v2

**Status:** Complete
**Next:** Phase 2 Step 8 — controls + ChimeraX figures

## Entry 021 — Screening Pipeline: Model Decision

**Date:** 2026-03-21
**Phase:** 4 — Virtual Screening (setup)

**IMPORTANT DECISION — VirtualFlow:**
VirtualFlow is the recommended screening workflow manager for this project.
Recommended based on Zhou et al. 2024 Nature Comms (RosettaVS + active learning).
Current interim approach uses direct AutoDock Vina on NIC5 for NSP12-NSP7 validation.
Full pan-coronavirus screen (all 8 interfaces) must use VirtualFlow.

**Current NIC5 status:**
- Enamine HAC 22-23 (1.1B compounds) downloaded to scratch
- Two-tier pharmacophore filter script ready (01_pharmacophore_filter.py)
- SLURM filter job ready (01_run_filter.sh)
- Direct Vina screening script ready (02_cgcp_screen_NSP12-NSP7.sh)

**TODO before full screen:**
- Check VirtualFlow on NIC5
- Migrate to VirtualFlow for full 1.1B run
- Run HAC 24-25 downloads after HAC 22-23 filtered

**Status:** In progress
**Next:** Submit filter job → dock → migrate to VirtualFlow

## Entry 022 — NIC5 Screening Pipeline: Filter + VirtualFlow Setup

**Date:** 2026-03-22

### Pharmacophore filter (direct Vina pipeline)
**Script:** rtc-screening/scripts/01_pharmacophore_filter.py
**Input:** enamine_HAC22-23.cxsmiles.bz2 (1.1B compounds, 24G)
**Jobs:** 10517215 (32 chunks) + 10517216 (merge) — RUNNING on NIC5

**Filter settings (updated after test):**
| Filter | Threshold | Reason |
|--------|-----------|--------|
| E1 aromatic | required | NSP12-NSP7 hydrophobic core |
| MW | 250-500 | PPI inhibitor range |
| sLogP | <= 3.5 | Solubility for PPI (tightened from 5.0) |
| HBD | <= 3 | Cell permeability |
| RotBonds | <= 10 | Binding entropy |
| QED | >= 0.4 | Drug-likeness |

**Test results (chunk 0 — 32.7M compounds):**
- Tier 1 passed: 26.3M (80%) — E1 + ADMET
- Tier 2 passed: 9.6M (29%) — E1 + E2 + E3

**After tightening logP to 3.5 + QED >= 0.4:**
- Expected Tier 1: ~30% of 1.1B = ~330M
- Expected Tier 2: ~10% of 1.1B = ~110M

### VirtualFlow setup
**Location:** /scratch/ulg/gigambd/onsekuye/virtualflow/
**Version:** VFVS (cloned from GitHub)
**Status:** Configured and folders prepared

**Control file settings:**
- partition: batch
- timelimit: 2-00:00:00
- docking_scenario_names: CGCP_NSP12-NSP7
- docking_scenario_programs: vina
- Pharmacophore box: center=(94.15, 80.23, 122.15) size=34x34x34A

**Ligand library:**
- tranches.sh: downloading overnight from Harvard (16 MB/s)
- collections.txt: 983,092 collections transferred as todo.all
- Pre-prepared PDBQT format — no conversion needed

### Tomorrow morning checklist:
- [ ] Check filter results: wc -l filtered_tier1_ALL.smi
- [ ] Check tranches download: du -sh virtualflow/input-files/ligand-library/
- [ ] Submit docking job array (direct Vina)
- [ ] Start VirtualFlow job (vf_start_jobline.sh)
- [ ] Begin HAC 24 download

**Status:** In progress
**Next:** Docking + VirtualFlow comparison run

## Entry 023 — Three Parallel Screening Runs Submitted

**Date:** 2026-03-23

**Filter results (completed overnight):**
- Tier 1: 657,357,899 compounds (60% of 1.1B)
- Tier 2: 225,014,734 compounds (20% of 1.1B)

**Three parallel runs submitted:**

| Job | Run | Library | Method | Compounds |
|-----|-----|---------|--------|-----------|
| 10521154 | Run 1 | Enamine 2018 | VirtualFlow + Vina | Full library |
| 10521155 | Run 2 | Enamine 2025 Tier 2 | Direct Vina | 10M |
| 10521156 | Run 3 | Enamine 2025 Tier 1 | Direct Vina | 10M |

**Pharmacophore box (all runs):**
- Center: (94.15, 80.23, 122.15) — E1 centroid
- Size: 34x34x34 A
- exhaustiveness=8, n_poses=5

**Scientific comparison:**
- 2018 vs 2025 library hit rates
- Tier 1 vs Tier 2 hit quality
- VirtualFlow vs Direct Vina results

**Status:** Running
**Next:** Collect results, analyze top hits, ChimeraX visualization

## Entry 024 — Phase 2 NSP12-NSP8: Step 1 Structural Verification

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 1

**Structure:** NSP12-NSP8_4/receptor_NSP12-NSP8_4.pdb
**Anchor:** LYS332 (NSP12 Chain A, cons=1.000)

**Audit results (7/7 PASS):**
| Check | Result | Detail |
|-------|--------|--------|
| C1: Chains A+B | ✅ PASS | Chains A (NSP12) + B (NSP8) present |
| C2: Chain sizes | ✅ PASS | NSP12=834 res, NSP8=114 res |
| C3: Anchor adjacency | ✅ PASS | LYS332 min dist to NSP8: 7.83A |
| C4: Backbone complete | ✅ PASS | 0 missing backbone atoms |
| C5: LYS332 correct | ✅ PASS | LYS at (95.339, 131.523, 109.793) |
| C6: Positive control | ✅ PASS | 29 NSP8 residues within 15A |
| C7: Negative control | ✅ PASS | Catalytic triad 42-48A away |

**Key coordinates:**
- LYS332 Cα: (95.339, 131.523, 109.793)
- ASP618: 48.3A | SER759: 42.8A | ASP760: 43.7A

**Note:** NSP12-NSP8 interface is larger than NSP12-NSP7
(29 vs ~15 NSP7 residues within 15A of anchor)

**Status:** Complete ✅
**Next:** Phase 2 Step 2 — Contact mapping

## Entry 025 — Phase 2 NSP12-NSP8: Step 2 Contact Mapping

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 2

**Results:**
- Total interface residues: 118 (NSP12=64, NSP8=54)
- Much larger interface than NSP12-NSP7 (29 residues)
- Conservation: computed from real aligned FASTA (5 coronaviruses)

**Top 5 by composite score:**
| Residue | Chain | Contacts | Conservation | Composite |
|---------|-------|----------|-------------|-----------|
| LEU387 | NSP12 | 81 | 1.000 | 1.000 |
| ARG80 | NSP8 | 67 | 1.000 | 0.931 |
| PHE368 | NSP12 | 57 | 1.000 | 0.881 |
| LEU389 | NSP12 | 69 | 0.800 | 0.881 |
| VAL330 | NSP12 | 54 | 1.000 | 0.867 |

**Note:** LYS332 anchor has cons=0.600 at residue level
(Phase 1 cons=1.000 was interface-level, not per-residue)
Salt bridge network still intact — ARG80(NSP8) and LYS127(NSP8)
provide electrostatic anchoring.

**Status:** Complete ✅
**Next:** Phase 2 Step 3 — Feature classification

## Entry 026 — NSP12-NSP8 Anchor Decision

**Date:** 2026-03-23
**Decision:** Dual anchor approach for NSP12-NSP8

| Anchor | Residue | Type | Conservation | Rationale |
|--------|---------|------|-------------|-----------|
| Primary | LEU387 | Hydrophobic core | 1.000 | Highest composite, fully conserved |
| Secondary | LYS332 | Electrostatic | 0.600 | Salt bridge LYS332-ASP99, interface defining |

**Scientific note:**
NSP12-NSP8 has different character from NSP12-NSP7.
NSP12-NSP7 = single aromatic anchor (PHE440).
NSP12-NSP8 = dual anchor (hydrophobic core + electrostatic).
Compounds must engage both elements for pan-coronavirus activity.

**Status:** Decision recorded ✅
**Next:** Phase 2 Step 3 — Feature classification

## Entry 027 — Phase 2 NSP12-NSP8: Step 3 Feature Classification

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 3

**Feature distribution (118 residues):**
| Feature | Count | Key residues (cons=1.000) |
|---------|-------|--------------------------|
| Hydrophobic | 62 | LEU387(anchor), VAL330, LEU389 |
| H-bond donor | 21 | ASN386, ASN118 |
| Aromatic | 15 | PHE368, TYR273 |
| Charged+ | 11 | ARG80, LYS127, ARG392 |
| Charged- | 7 | ASP390, ASP112 |
| Anchor primary | 1 | LEU387 |
| Anchor secondary | 1 | LYS332 |

**Architecture:** Hydrophobic/aromatic core surrounded by charged ring
Classic PPI druggable architecture — more complex than NSP12-NSP7

**Status:** Complete ✅
**Next:** Phase 2 Step 4 — DBSCAN clustering

## Entry 028 — Phase 2 NSP12-NSP8: Step 4 DBSCAN Clustering

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 4

**Results:**
- Clusters: 1 (all 118 residues in one cluster)
- Radius: 29.88Å — very large, entire interface contiguous
- MeanCons: 0.829 | MeanComp: 0.447
- Both anchors in Cluster 0 — PRIMARY PHARMACOPHORE

**Note:** Unlike NSP12-NSP7 (3 clusters), NSP12-NSP8 forms
one large contiguous pharmacophore zone. Spatial clustering
cannot sub-divide it. Pharmacophore core will be defined by
conservation + composite thresholds in Steps 5-6.

**Threshold for Step 6:**
- INCLUDE: cons >= 0.800 AND composite >= 0.600
- SECONDARY: cons >= 0.600

**Status:** Complete ✅
**Next:** Phase 2 Step 5 — Conservation overlay

## Entry 029 — Phase 2 NSP12-NSP8: Step 5 Conservation Overlay

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 5

**Conservation tiers:**
| Tier | n | Mean composite |
|------|---|----------------|
| Identical (1.000) | 64 | 0.465 |
| High (≥0.800) | 18 | 0.529 |
| Moderate (≥0.600) | 25 | 0.372 |
| Variable (<0.600) | 11 | 0.383 |

**Top pharmacophore candidates (cons≥0.800, comp≥0.600):**
20 residues identified

**Key findings:**
- LEU387 (primary anchor) cons=1.000, comp=1.000 — top candidate
- ARG80/LYS127 (NSP8) cons=1.000 — electrostatic partners
- PHE368/TYR273 cons=1.000 — aromatic druggable features
- LYS332 (secondary anchor) cons=0.600 — MODERATE tier confirmed

**Status:** Complete ✅
**Next:** Phase 2 Step 6 — Integrated assessment

## Entry 030 — Phase 2 NSP12-NSP8: Step 6 Integrated Assessment

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 6

**Results:**
- ANCHOR_PRIMARY: 1 (LEU387)
- ANCHOR_SECONDARY: 1 (LYS332)
- INCLUDE: 19
- SECONDARY: 30
- EXCLUDE: 67

**Pharmacophore candidates (21 total):**
NSP12: LEU387, LYS332, PHE368, VAL330, TYR273, ARG392, LEU329, LEU389, ASN386, LEU371, SER518, THR324
NSP8:  ARG80, LYS127, LEU91, ILE119, TYR149, PRO116, MET87, VAL115, ASN118

**Three pharmacophoric elements:**
- E1: Hydrophobic/aromatic core (LEU387, PHE368, TYR273, VAL330)
- E2: Electrostatic cluster (ARG80, LYS127, ARG392, LYS332)
- E3: H-bond zone (ASN386, SER518, THR324, ASN118)

**Status:** Complete ✅
**Next:** Phase 2 Step 7 — Pharmacophore hypothesis

## Entry 031 — Phase 2 NSP12-NSP8: Step 7 Pharmacophore Hypothesis

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 7

**Pharmacophore: CGCP-NSP12-NSP8-v1**

| Element | Name | Residues | Centroid | Radius |
|---------|------|----------|---------|--------|
| E1 | Hydrophobic/aromatic core | 13 | (98.66, 121.71, 110.81) | 21.03 Å |
| E2 | Electrostatic cluster | 4 | (97.35, 118.04, 116.80) | 24.20 Å |
| E3 | H-bond zone | 4 | (97.50, 117.70, 111.83) | 25.19 Å |

**Key difference vs NSP12-NSP7:**
NSP12-NSP7 = single aromatic pocket (PHE440)
NSP12-NSP8 = multi-pharmacophore (hydrophobic + electrostatic + H-bond)
Compounds must satisfy all three elements for pan-coronavirus activity.

**Docking box center:** E1 centroid (98.66, 121.71, 110.81)
**Search radius:** 21.03 Å

**Status:** Complete ✅
**Next:** Phase 2 Step 8 — controls + ChimeraX figures

## Entry 032 — Phase 2 NSP12-NSP8: Step 8 Controls + ChimeraX

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP12-NSP8 | **Step:** 8

**ChimeraX visualization:**
- Session: CGCP/02-deep-dive/NSP12-NSP8/step-08-controls/step08_pharmacophore_NSP12-NSP8.cxs
- Figure: Fig_Step08_ChimeraX_NSP12-NSP8.png

**Color scheme:**
- NSP12 cartoon: gray transparent + blue surface
- NSP8 cartoon: green
- E1 LEU387 anchor: black sphere (size 1.8)
- E1 NSP12 members: red spheres
- E1 NSP8 members: orange spheres
- E2 electrostatic: blue spheres (LYS332, ARG392, ARG80, LYS127)
- E3 H-bond zone: green spheres (ASN386, SER518, THR324, ASN118)

**Phase 2 NSP12-NSP8 COMPLETE ✅**

All steps completed:
- Step 1: Structural verification (7/7 PASS)
- Step 2: Contact mapping (118 residues)
- Step 3: Feature classification (dual anchor decision)
- Step 4: DBSCAN clustering (1 cluster — contiguous interface)
- Step 5: Conservation overlay (64 identical residues)
- Step 6: Integrated assessment (21 candidates)
- Step 7: Pharmacophore hypothesis (CGCP-NSP12-NSP8-v1)
- Step 8: ChimeraX visualization

**Next interface:** NSP9-NSP12 (score 5/6, druggability 0.895, anchor ARG733)

## Entry 033 — Phase 2 NSP9-NSP12: Step 1 Structural Verification

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Step:** 1

**Structure:** NSP9-NSP12_5/receptor_NSP9-NSP12_5.pdb
**Chains:** A=NSP12 (929 res), G=NSP9 (113 res)
**Anchor:** ARG733 (NSP12, cons=1.000)

**Audit: 7/7 PASS**
- ARG733 Cα: (136.513, 165.248, 165.871)
- Min dist to NSP9: 7.57Å
- NSP9 residues within 15Å: 15
- Catalytic triad: 32-34Å away

**Status:** Complete ✅
**Next:** Step 2 — Contact mapping

## Entry 034 — Phase 2 NSP9-NSP12: Step 2 Contact Mapping

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Step:** 2

**Results:**
- Total interface residues: 51 (NSP12=30, NSP9=21)
- Compact interface vs NSP12-NSP8 (118 residues)

**Top 5 by composite:**
| Residue | Chain | Contacts | Conservation | Composite |
|---------|-------|----------|-------------|-----------|
| ASN2 | NSP9 | 337 | 1.000 | 1.000 |
| LEU4 | NSP9 | 271 | 1.000 | 0.922 |
| ARG733★ | NSP12 | 223 | 1.000 | 0.865 |
| ASN96 | NSP9 | 209 | 1.000 | 0.848 |
| LEU97 | NSP9 | 175 | 1.000 | 0.808 |

**Note:** NSP9 side dominates top contacts.
ARG733 is anchor but NSP9 N-terminus drives the interface.
Compound must engage NSP9 surface heavily.

**Status:** Complete ✅
**Next:** Step 3 — Feature classification

## Entry 035 — Phase 2 NSP9-NSP12: Step 3 Feature Classification

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Step:** 3

**Feature distribution (51 residues):**
| Feature | Count | Key residues (cons=1.000) |
|---------|-------|--------------------------|
| Hydrophobic | 21 | LEU4, LEU97, VAL233 |
| H-bond donor | 13 | ASN2(top), ASN96, ASN1 |
| Aromatic | 8 | PHE75(NSP9), TYR728 |
| Charged- | 5 | ASP221, ASP291 |
| Charged+ | 3 | ARG735, ARG99 |
| Anchor | 1 | ARG733 |

**Interface character:** H-bond donor dominated
NSP9 N-terminus (ASN1/ASN2/LEU4) drives binding.
ARG733+ARG735 electrostatic anchors on NSP12 side.

**Status:** Complete ✅
**Next:** Step 4 — DBSCAN clustering

## Entry 036 — Phase 2 NSP9-NSP12: Steps 4+5

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Steps:** 4+5

**DBSCAN:** 1 cluster (51 residues) — contiguous interface
**Conservation:** identical=31, high=4, moderate=7, variable=9

**Pharmacophore preview (21 candidates):**
- NSP9 N-terminus: ASN2, LEU4, ASN96, LEU97, ASN1 (all cons=1.000)
- NSP12: ARG733★, VAL233, ARG735 (all cons=1.000)
- Strong pan-coronavirus interface

**Status:** Complete ✅
**Next:** Steps 6+7 — Integrated assessment + Pharmacophore hypothesis

## Entry 037 — Phase 2 NSP9-NSP12: Steps 6+7

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Steps:** 6+7

**Step 6:** 20 pharmacophore candidates
- ANCHOR: ARG733
- INCLUDE: 19 residues (NSP12=6, NSP9=13)

**Step 7: CGCP-NSP9-NSP12-v1**
| Element | Residues | Centroid | Radius |
|---------|----------|---------|--------|
| E1 NSP9 core | 8 | (134.22,168.35,175.83) | 16.74Å |
| E2 electrostatic | 3 | (133.78,163.89,167.50) | 7.41Å |
| E3 supporting | 4 | (134.55,165.95,175.23) | 12.08Å |

**Unique feature:** 4 asparagines in E1 (ASN1/ASN2/ASN95/ASN96)
Highly selective for coronaviruses — unusual H-bond cluster.

**Status:** Complete ✅
**Next:** Step 8 — ChimeraX + commit

## Entry 038 — Phase 2 NSP9-NSP12: Step 8 ChimeraX

**Date:** 2026-03-23
**Phase:** 2 | **Interface:** NSP9-NSP12 | **Step:** 8

**ChimeraX files:**
- Session: CGCP/02-deep-dive/NSP9-NSP12/step-08-controls/step08_pharmacophore_NSP9-NSP12.cxs
- Figure: Fig_Step08_ChimeraX_NSP9-NSP12.png

**Phase 2 NSP9-NSP12 COMPLETE ✅**

**Next interface:** NSP10-NSP16 (score 6/6, cons=0.91, anchor LYS93)

## Entry 039 — Session Summary 2026-03-23

**Completed today:**

### CGCP Pipeline Progress:
- ✅ NSP12-NSP7: Steps 6-8 complete (CGCP-NSP12-NSP7-v1)
- ✅ NSP12-NSP8: Steps 1-8 complete (CGCP-NSP12-NSP8-v1)
- ✅ NSP9-NSP12: Steps 1-8 complete (CGCP-NSP9-NSP12-v1)

### NIC5 Screening (running):
- Job 10521154 (VirtualFlow 2018) — resubmitted with $GLOBALSCRATCH/vf_tmp fix
- Job 10521155 (Direct Vina Tier2 2025) — running
- Job 10521156 (Direct Vina Tier1 2025) — pending
- Filter complete: Tier1=657M, Tier2=225M from 1.1B HAC22-23

### Infrastructure:
- prism_style.py module created — shared Prism aesthetics
- Steps 4+5 and 6+7 combined for efficiency going forward
- NpEncoder JSON fix applied to all new scripts
- VirtualFlow /tmp issue fixed — now uses /scratch/ulg/gigambd/onsekuye/vf_tmp

**Tomorrow:**
- Check NIC5 job results
- Continue with NSP10-NSP16 (anchor LYS93, score 6/6)
- Then NSP7-NSP8, NSP10-NSP14, NSP15
- Write formal Methods section

**Pharmacophore summary so far:**
| Interface | Pharmacophore | Anchor | E1 | E2 | E3 |
|-----------|--------------|--------|----|----|-----|
| NSP12-NSP7 | CGCP-NSP12-NSP7-v1 | PHE440 | aromatic | electrostatic | distal |
| NSP12-NSP8 | CGCP-NSP12-NSP8-v1 | LEU387 | hydrophobic | electrostatic | H-bond |
| NSP9-NSP12 | CGCP-NSP9-NSP12-v1 | ARG733 | NSP9 Asn cluster | electrostatic | supporting |

## Entry 040 — Phase 2 NSP10-NSP16: Steps 1-3

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP10-NSP16 | **Steps:** 1-3

**Structure note:** Polyprotein absolute numbering
- Chain A = NSP16 (residues 6798-7096, 299 AA)
- Chain B = NSP10 (residues 4271-4402, 116 AA)
- Anchor: B4346=LYS (protein pos 76 = canonical LYS93)

**Step 1: 7/7 PASS**
- LYS93(B4346) at (74.536, 12.890, 9.624)
- 24 NSP16 residues within 15Å
- Zn site 22.53Å from anchor

**Step 2: 51 interface residues (NSP16=27, NSP10=24)**
- Top: NSP16-ASP107(1.000), NSP10-LEU28(0.863)
- Anchor LYS93 comp=0.637

**Step 3: Feature distribution:**
- Hydrophobic=25, H-bond=14, Charged+=6, Charged-=3, Aromatic=2

**Status:** Steps 1-3 Complete ✅
**Next:** Steps 4+5 — DBSCAN + conservation

## Entry 041 — Phase 2 NSP10-NSP16: Steps 4+5

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP10-NSP16 | **Steps:** 4+5

**DBSCAN:** 1 cluster (51 residues) — contiguous
**Conservation:** mean=0.902 — HIGHEST of all interfaces so far
- Identical=36, High=7, Moderate=6, Variable=2

**Top candidates (cons>=0.800, comp>=0.500):** 17
- NSP16-ASP107 (1.000/1.000) — salt bridge core
- NSP16-GLN88 (1.000/0.858)
- NSP10-LYS76 anchor (1.000/0.637)

**Status:** Complete ✅
**Next:** Steps 6+7 — assessment + pharmacophore

## Entry 042 — Phase 2 NSP10-NSP16: Steps 6+7

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP10-NSP16 | **Steps:** 6+7

**Step 6:** 10 pharmacophore candidates
- ANCHOR: LYS76/LYS93 (NSP10)
- INCLUDE: 9 residues (NSP16=6, NSP10=3)

**Step 7: CGCP-NSP10-NSP16-v1**
| Element | Residues | Centroid | Radius |
|---------|----------|---------|--------|
| E1 salt bridge | 3 | (77.61,17.38,10.88) | 7.43Å |
| E2 hydrophobic | 7 | (72.53,22.57,18.63) | 15.18Å |

**Most selective interface** — cons=0.902, 10 candidates only.
Core salt bridge LYS93(NSP10)-ASP107(NSP16) must be mimicked.

**Status:** Complete ✅
**Next:** Step 8 — ChimeraX

## Entry 043 — Phase 2 NSP10-NSP16: Step 8 ChimeraX

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP10-NSP16 | **Step:** 8

**ChimeraX files:**
- Session: CGCP/02-deep-dive/NSP10-NSP16/step-08-controls/step08_pharmacophore_NSP10-NSP16.cxs
- Figure: Fig_Step08_ChimeraX_NSP10-NSP16.png

**Phase 2 NSP10-NSP16 COMPLETE ✅**

**Next interface:** NSP7-NSP8 (score 6/6, druggability 0.531, anchor PHE92)

## Entry 044 — Phase 2 NSP7-NSP8: Steps 1-3

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP7-NSP8 | **Steps:** 1-3

**Structure:** ModeB_AF3 (Mode A not druggable)
**Chains:** A=NSP8 (198 res), B=NSP7 (83 res)
**Anchor:** PHE92 at (-3.107, -13.031, -12.646)

**Step 1: 7/7 PASS**
- PHE92 min dist to NSP7: 6.78Å
- 36 NSP7 residues within 15Å

**Step 2: 75 interface residues (NSP8=35, NSP7=40) — largest interface**
- PHE92 anchor comp=0.900
- NSP8-ARG96 top (1.000), NSP7-MET75 (0.926)

**Step 3:** hydrophobic=40, hbond=20, charged+=8, charged-=5

**Status:** Complete ✅
**Next:** Steps 4+5 — DBSCAN + conservation

## Entry 045 — Phase 2 NSP7-NSP8: Steps 4+5

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP7-NSP8 | **Steps:** 4+5

**DBSCAN:** 1 cluster (75 residues) — largest interface
**Conservation:** mean=0.660 — lowest of all interfaces
- Identical=13, High=8, Moderate=33, Variable=21

**Note:** Low mean conservation driven by NSP7 variable periphery.
Core pharmacophore (7 candidates) has strong conservation.

**Pharmacophore preview (cons>=0.800, comp>=0.500):** 7
- NSP8-LEU98 (1.000/0.917), PHE92★ (0.800/0.900)
- NSP7-SER57 (1.000/0.814), NSP8-MET94 (1.000/0.750)

**Status:** Complete ✅
**Next:** Steps 6+7

## Entry 046 — Phase 2 NSP7-NSP8: Steps 6+7

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP7-NSP8 | **Steps:** 6+7

**Step 6:** 6 pharmacophore candidates (most focused)
- ANCHOR: PHE92 (0.800/0.900)
- INCLUDE: LEU98, MET94, ARG111 (NSP8) + SER57 (NSP7) + PRO116

**Step 7: CGCP-NSP7-NSP8-v1**
| Element | Residues | Centroid | Radius |
|---------|----------|---------|--------|
| E1 hydrophobic core | 4 | (-5.78,-13.64,-14.66) | 11.49Å |
| E2 NSP7 contact | 1 | (-13.68,-6.02,-8.89) | 0.00Å |
| E3 extended | 1 | (-15.40,-0.39,-11.71) | 0.00Å |

**Most focused pharmacophore** — drug must fit PHE92/LEU98/MET94/ARG111 pocket.
Low conservation (0.660) — SARS-CoV-2 selective compound likely.

**Status:** Complete ✅
**Next:** Step 8 — ChimeraX

## Entry 047 — Phase 2 NSP7-NSP8: Step 8 ChimeraX

**Date:** 2026-03-24
**Phase:** 2 | **Interface:** NSP7-NSP8 | **Step:** 8

**ChimeraX files:**
- Session: CGCP/02-deep-dive/NSP7-NSP8/step-08-controls/step08_pharmacophore_NSP7-NSP8.cxs
- Figure: Fig_Step08_ChimeraX_NSP7-NSP8.png

**Phase 2 NSP7-NSP8 COMPLETE ✅**

## Entry 048 — Steps 1-3: NSP10-NSP14, NSP13-Helicase, NSP12-NSP13, NSP15

**Date:** 2026-03-24
**Phase:** 2 | **Steps:** 1-3 | **All 4: 7/7 PASS**

| Interface | Residues | Anchor | Top composite | Character |
|-----------|----------|--------|--------------|-----------|
| NSP10-NSP14 | 114 | HIS80 (1.000) | PHE19 (1.000) | Largest, aromatic+hydrophobic |
| NSP13-Helicase | 33 | LYS414 (0.750) | ILE480 (0.750) | Compact homodimer |
| NSP12-NSP13 | 12 | TYR903 (1.000) | MET902 (1.000) | Smallest interface (12 res) |
| NSP15 | 63 | ASP40 (0.750) | THR286 (0.750) | Homodimer, H-bond rich |

**Status:** Complete ✅
**Next:** Steps 4+5 for all four interfaces

## Entry 049 — Steps 4+5: remaining 4 interfaces

**Date:** 2026-03-24
**Phase:** 2 | **Steps:** 4+5

| Interface | Clusters | Cons | Candidates | Note |
|-----------|----------|------|-----------|------|
| NSP10-NSP14 | 1 | 0.739 | 25 | Rich interface |
| NSP13-Helicase | 4 | 0.750 | 0 | Lower threshold needed |
| NSP12-NSP13 | 1 | 0.933 | 6 | Best conservation |
| NSP15 | 1 | 0.750 | 0 | Lower threshold needed |

**Decision:** NSP13-Helicase + NSP15 use cons>=0.600 threshold in Step 6
(all residues at moderate conservation — biology of homodimer interfaces)

**Status:** Complete ✅
**Next:** Steps 6+7

## Entry 051 — Step 8 ChimeraX: All remaining interfaces complete

**Date:** 2026-03-24
**Phase:** 2 | **Step:** 8 — ALL 9 INTERFACES

**ChimeraX sessions saved:**
- NSP10-NSP14: step-08-controls/step08_pharmacophore_NSP10-NSP14.cxs
- NSP13-Helicase: step-08-controls/step08_pharmacophore_NSP13-Helicase.cxs
- NSP12-NSP13: step-08-controls/step08_pharmacophore_NSP12-NSP13.cxs
- NSP15: step-08-controls/step08_pharmacophore_NSP15.cxs

**PHASE 2 FULLY COMPLETE ✅**

All 9 CGCP pharmacophores defined and visualized:
| Pharmacophore | Anchor | E1 | E2 | E3 |
|--------------|--------|----|----|-----|
| NSP12-NSP7-v1 | PHE440 | aromatic core | electrostatic | distal |
| NSP12-NSP8-v1 | LEU387 | hydrophobic | electrostatic | H-bond |
| NSP9-NSP12-v1 | ARG733 | NSP9 Asn cluster | electrostatic | supporting |
| NSP10-NSP16-v1 | LYS93 | salt bridge | hydrophobic/polar | — |
| NSP7-NSP8-v1 | PHE92 | hydrophobic core | NSP7 contact | extended |
| NSP10-NSP14-v1 | HIS80 | aromatic/HIS core | NSP14 zone | — |
| NSP13-Helicase-v1 | LYS414 | LYS414+ILE480+HIS482 | NSP13b | NSP13a ext |
| NSP12-NSP13-v1 | TYR903 | TYR903/MET902 | NSP13 zone | — |
| NSP15-v1 | ASP40 | ASP40+GLU171+ALA172 | NSP15b | NSP15a ext |

**Next:** VirtualFlow multi-interface setup + manuscript

## Entry 052 — NSP10-NSP16: Zn2+ analysis

**Date:** 2026-03-24

**Finding:** NSP10 has 2 Zn2+ ions (zinc finger domain)
- Zn1 (B4401): 5.47Å from LYS76 anchor — RELEVANT
- Zn2 (B4402): 22.55Å from anchor — not relevant

**Implication:**
Zn1 finger (CYS74-CYS77-HIS83-CYS90) stabilizes LYS76 pocket.
Screening hits must be filtered for Zn-chelating PAINS:
- Thiosemicarbazones
- Hydroxamic acids
- 8-hydroxyquinolines
- Catechols

NSP12-NSP8: No metals confirmed — pharmacophore clean.
All other interfaces: No metals.

**Updated:** pharmacophore_NSP10-NSP16.json with zn_note

## Entry 053 — NSP10-NSP16: ChimeraX updated with Zn1

**Date:** 2026-03-24
- Added Zn1 (B4401) gold sphere to ChimeraX session
- Coordinating residues CYS74/CYS77/HIS83/CYS90 shown
- Distance label: Zn1-LYS76 = 5.47Å
- Updated session + new figure: Fig_Step08_ChimeraX_NSP10-NSP16_Zn.png

## Entry 054 — Pre-screening quality audit: ALL 9 interfaces

**Date:** 2026-03-24

**Audit results:**
| Interface | Metals | Ligands | MissBB | AltConf | Status |
|-----------|--------|---------|--------|---------|--------|
| NSP12-NSP7 | none | none | 0 | 0 | ✅ |
| NSP12-NSP8 | none | none | 0 | 0 | ✅ |
| NSP9-NSP12 | none | none | 0 | 0 | ✅ |
| NSP10-NSP16 | Zn1+Zn2 | none | 0 | 0 | ✅ Zn noted |
| NSP7-NSP8 | none | none | 0 | 0 | ✅ |
| NSP10-NSP14 | none | none | 0 | 0 | ✅ |
| NSP13-Helicase | none | none | 0 | 0 | ✅ |
| NSP12-NSP13 | none | none | 0 | 0 | ✅ |
| NSP15 | none | none | 0 | 2 | ✅ ARG136 >31A from pharmacophore |

**All 9 interfaces CLEARED for VirtualFlow.**

## Entry 055 — Session Summary 2026-03-24

**Completed today:**

### CGCP Phase 2 — ALL 9 INTERFACES COMPLETE:
- ✅ NSP10-NSP16: Steps 1-8 complete (CGCP-NSP10-NSP16-v1)
- ✅ NSP7-NSP8: Steps 1-8 complete (CGCP-NSP7-NSP8-v1)
- ✅ NSP10-NSP14: Steps 1-8 complete (CGCP-NSP10-NSP14-v1)
- ✅ NSP13-Helicase: Steps 1-8 complete (CGCP-NSP13-Helicase-v1)
- ✅ NSP12-NSP13: Steps 1-8 complete (CGCP-NSP12-NSP13-v1)
- ✅ NSP15: Steps 1-8 complete (CGCP-NSP15-v1)

### Quality audit completed:
- All 9 interfaces cleared for screening
- NSP10-NSP16: Zn1 documented + ChimeraX updated
- NSP15: ARG136 alt conf >31A from pharmacophore — no concern

### VirtualFlow multi-interface setup:
- 3 receptors already prepared (NSP12-NSP7, NSP12-NSP8, NSP9-NSP12)
- Setup script ready but hit file count quota limit on NIC5
- Need to investigate inode limit tomorrow before proceeding

### NIC5 screening running:
- Run 2 (Tier2 10M) still running
- VirtualFlow job 10521518 still pending

**Tomorrow:**
1. Check NIC5 job completion + results
2. Investigate file count quota — clean up if needed
3. Complete VirtualFlow multi-interface setup
4. Start manuscript writing (Methods section)

## Entry 056 — Structure provenance documentation

**Date:** 2026-03-26

| Interface | PDB ID | Method | Resolution | Chains |
|-----------|--------|--------|-----------|--------|
| NSP12-NSP7 | 7C2K | Cryo-EM | 2.93 Å | A+C |
| NSP12-NSP8 | 7C2K | Cryo-EM | 2.93 Å | A+B |
| NSP9-NSP12 | 8SQK | Cryo-EM | 3.01 Å | A+G |
| NSP10-NSP16 | 6W4H | X-ray | 1.80 Å | A+B |
| NSP7-NSP8 | AlphaFold3 | Computational | — | A+B |
| NSP10-NSP14 | 7DIY | X-ray | 2.69 Å | A+B |
| NSP13-Helicase | 7NIO | X-ray | 2.20 Å | A+E |
| NSP12-NSP13 | 7RDY | Cryo-EM | 3.10 Å | A+E |
| NSP15 | 9HH5 | X-ray | 2.08 Å | A+B |

**NSP7-NSP8 AF3 rationale:**
Crystal structures 6NUR and 7BV2 (ModeA) have PHE92 35Å from NSP7 partner — 
not at the interface. AF3 ModeB (iPTM=0.85 for local interface) places PHE92 
at 6.78Å — confirmed druggable. Only AF3 structure in the pipeline.

---

## SCRIPT INDEX — Full Pipeline Reference
## Added: 2026-04-04
## Purpose: Quick reference for anyone reading the WORKLOG

=======================================================================
ENVIRONMENT OVERVIEW
=======================================================================

  WSL2 (Laptop)  : Ubuntu 24.04 | conda env: rtc-discovery (Python 3.10)
                   ~/projects/rtc-pan-coronavirus/
  NIC5 (HPC)     : CECI cluster | conda env: rtc-screening
                   /scratch/ulg/gigambd/onsekuye/rtc-screening/
  GitHub         : github.com/nsolly03/panCov-rtc-discovery

=======================================================================
SECTION A — PHASE 0: INFRASTRUCTURE & STRUCTURE PREPARATION (WSL2)
=======================================================================

  setup_rtc_project.sh
    Purpose : Creates full project directory tree
    Run     : bash setup_rtc_project.sh
    Output  : ~/projects/rtc-pan-coronavirus/ scaffold

  download_pdb.py  (ad hoc inline scripts)
    Purpose : Download PDB files from RCSB for all 9 interfaces
    Run     : python3 download_pdb.py
    Output  : 00-reference/pdb_structures/*.pdb

=======================================================================
SECTION B — PHASE 1: AF3 VALIDATION (WSL2)
=======================================================================

  Scripts: CGCP/scripts/phase-1/
  Naming : 04_validate_[INTERFACE]_[N].py  (N = interface index 1–9)

  04_validate_NSP12-NSP7_3.py    — AF3 iPTM=0.81, F1=0.951 PASS
  04_validate_NSP12-NSP8_4.py    — AF3 iPTM=0.85, F1=0.934 PASS
  04_validate_NSP9-NSP12_5.py    — AF3 iPTM=0.77, F1=0.837 PASS
  04_validate_NSP10-NSP16_2.py   — AF3 iPTM=0.79, F1=0.878 PASS
  04_validate_NSP7-NSP8_6.py     — AF3 iPTM=0.87, F1=0.0 FAIL (geometry)
  04_validate_NSP10-NSP14_2.py   — AF3 iPTM=0.89, fold only
  04_validate_NSP13-Helicase_7.py — AF3 monomer (homodimer, no iPTM)
  04_validate_NSP12-NSP13_8.py   — AF3 iPTM=0.20 FAIL (PAE=24.95 Å)
  04_validate_NSP15_9.py         — AF3 monomer, RMSD=0.437 Å PASS

  Each script runs:
    Step 1: AF3 confidence scores (iPTM, pTM, chain_pair_iptm, PAE)
    Step 2: Parse crystal + AF3 structures
    Step 3: Interface residue identification (5.0 Å cutoff)
    Step 4: Consensus hotspots across crystal structures
    Step 5: RMSD per chain (AF3 fold quality)
    Step 6: Overall assessment (gate PASS/FAIL)
  Output: 02-validation/[INTERFACE]/validation_result_[N].json

=======================================================================
SECTION C — PHASE 2: CGCP PIPELINE — STEPS 1–8 (WSL2)
=======================================================================

  Location: CGCP/scripts/phase-2/
  Shared module: CGCP/scripts/prism_style.py
    Purpose: GraphPad Prism publication style for all matplotlib figures
             (white bg, no grid, outward ticks, Arial font, flat colors)

  ── STEP 1–3 COMBINED SCRIPTS ──────────────────────────────────────

  step01_structural_verification_NSP12-NSP7.py  [early dev, replaced]
  step01_structural_verification_NSP9-NSP12.py  [early dev, replaced]
  step02_contact_mapping_NSP9-NSP12.py          [early dev, replaced]
  step03_feature_classification_NSP9-NSP12.py   [early dev, replaced]

  → Consolidated into combined scripts (preferred):

  step01_02_03_NSP12-NSP7.py     — Steps 1-3: NSP12-NSP7 (+ NSP12-NSP8)
  step01_02_03_NSP10-NSP16.py    — Steps 1-3: NSP10-NSP16
  step01_02_03_NSP7-NSP8.py      — Steps 1-3: NSP7-NSP8 (ModeB AF3)
  step01_02_03_remaining_interfaces.py  — Steps 1-3: NSP10-NSP14,
                                           NSP13-Helicase, NSP12-NSP13,
                                           NSP15 (4 interfaces in one run)
  Each runs:
    Step 1: 7-point structural audit (C1–C7, all must PASS)
    Step 2: Contact mapping (5.0 Å Cα cutoff) + composite scoring
            Composite = 0.40×contacts + 0.30×BSA + 0.30×conservation
    Step 3: Feature classification (anchor/aromatic/hydrophobic/
            charged_pos/charged_neg/hbond_donor)
  Output: step-03-features/feature_classification_[INTERFACE].tsv
          step-03-features/Fig_Steps01-03_[INTERFACE].png

  ── STEP 4–5 COMBINED SCRIPTS ──────────────────────────────────────

  step04_dbscan_clustering_NSP12-NSP8.py   [early dev, interface-specific]
  step05_conservation_overlay_NSP12-NSP8.py [early dev, interface-specific]

  → Consolidated into combined scripts (preferred):

  step04_05_dbscan_conservation_NSP9-NSP12.py
  step04_05_dbscan_conservation_NSP10-NSP16.py
  step04_05_dbscan_conservation_NSP7-NSP8.py
  step04_05_remaining_interfaces.py   — NSP10-NSP14, NSP13-Helicase,
                                         NSP12-NSP13, NSP15

  Each runs:
    Step 4: DBSCAN clustering (eps=8.0 Å, min_samples=2)
            → PRIMARY/SECONDARY/SUPPORTING/DEPRIORITIZE per cluster
    Step 5: Conservation overlay (5 coronavirus species)
            → identical/high/moderate/variable tiers
  Output: step-04-clusters/clusters_[INTERFACE].tsv/.json
          step-05-conservation/conservation_overlay_[INTERFACE].tsv/.json
          step-04-clusters/Fig_Steps04-05_[INTERFACE].png

  ── STEP 6–7 COMBINED SCRIPTS ──────────────────────────────────────

  step06_integrated_assessment_NSP12-NSP8.py  [early dev]
  step07_pharmacophore_hypothesis_NSP12-NSP8.py [early dev]

  → Consolidated into combined scripts (preferred):

  step06_07_assessment_pharmacophore_NSP9-NSP12.py
  step06_07_assessment_pharmacophore_NSP10-NSP16.py
  step06_07_assessment_pharmacophore_NSP7-NSP8.py
  step06_07_remaining_interfaces.py  — NSP10-NSP14, NSP13-Helicase,
                                        NSP12-NSP13, NSP15

  Each runs:
    Step 6: Evidence scoring (E1–E6 binary criteria, max score=6)
            Decision: ANCHOR / INCLUDE / SECONDARY / EXCLUDE
            Threshold: cons≥0.800 + comp≥0.600 (standard)
                       cons≥0.600 + comp≥0.500 (homodimers: NSP13, NSP15)
    Step 7: Pharmacophore hypothesis
            Elements: E1=anchor+top chain1, E2=partner chain, E3=rest
            Tolerance: 1.0Å (charged/anchor), 1.5Å (aromatic), 2.0Å (rest)
  Output: step-06-assessment/integrated_assessment_[INTERFACE].tsv/.json
          step-07-pharmacophore/pharmacophore_[INTERFACE].tsv/.json
          step-06-assessment/Fig_Step06_Assessment_[INTERFACE].png
          step-07-pharmacophore/Fig_Step07_Pharmacophore_[INTERFACE].png

  ── STEP 7 HOMODIMER FIX ───────────────────────────────────────────

  step07_fix_homodimer_elements.py
    Purpose : Fixes E1/E2/E3 element assignment for NSP13-Helicase
              and NSP15 where all residues have uniform conservation
    Applies : NSP13-Helicase (E1: LYS414+ILE480+HIS482+ASP580+LYS477)
              NSP15 (E1: ASP40+ALA172+GLU171+VAL41+GLY14+LEU168)
    Run     : python3 step07_fix_homodimer_elements.py

  ── STEP 8: ChimeraX VISUALIZATION (manual, WSL2) ──────────────────

  Sessions saved as .cxs files:
    CGCP/02-deep-dive/[INTERFACE]/step-08-controls/
      step08_pharmacophore_[INTERFACE].cxs   — ChimeraX session
      Fig_Step08_ChimeraX_[INTERFACE].png    — publication figure

  Color scheme: grey cartoon | green partner | light blue surface
                black anchor sphere | red E1 | blue E2 | green E3
  Special: NSP10-NSP16 has Zn1 gold sphere (B4401, 5.47 Å from LYS76)

=======================================================================
SECTION D — ANALYSIS & DOCUMENTATION SCRIPTS (WSL2)
=======================================================================

  structure_selection_per_interface.py
    Purpose : Publication figure per interface — PDB vs AF3 side by side
              Left panel: resolution bars + R-free diamonds
              Right panel: AF3 iPTM/pTM/F1 + outcome badge
    Output  : CGCP/02-deep-dive/structure_selection/
              Fig_StructureSelection_[INTERFACE].png/.pdf

  structure_selection_figure.py  [earlier combined version, superseded]
    Purpose : 3×3 combined figure (all 9 interfaces, resolution only)

  structure_provenance_audit.py  [inline script]
    Purpose : Reads REMARK headers from all PDB files to extract
              experimental method and resolution for manuscript

  metal_audit.py  [inline script]
    Purpose : Checks all 9 receptor PDBs for Zn/metal ions
              → Found Zn1+Zn2 in NSP10-NSP16 only
              → Zn1 (B4401) 5.47 Å from LYS76 anchor

  cgcp_methodology.js  (Node.js / docx library)
    Purpose : Generates CGCP_Methodology.docx — full methodology document
              with step-by-step pipeline description, per-interface
              results, pre-screening audit, AF3 assessment table
    Run     : node cgcp_methodology.js
    Output  : CGCP_Methodology.docx

=======================================================================
SECTION E — HPC SCREENING SCRIPTS (NIC5)
=======================================================================

  Location: /scratch/ulg/gigambd/onsekuye/rtc-screening/scripts/

  02_dock_vina.sh
    Purpose : SLURM array job — direct AutoDock Vina screening
    Submit  : sbatch --array=1-100 02_dock_vina.sh
    Config  : reads from rtc-screening/receptors/config_[INTERFACE].txt
    Output  : rtc-screening/results/scores_task*.tsv
    Library : 2025 Enamine HAC22-23 Tier2 10M + Tier1 10M

  setup_vf_all.sh  [PENDING — inode limit issue]
    Purpose : Prepares all 9 interfaces for VirtualFlow multi-scenario
              - Converts PDB → PDBQT (obabel --partialcharge gasteiger -xr)
              - Writes vina config for each interface
              - Copies to VirtualFlow input-files/receptors/
              - Updates all.ctrl docking_scenario_names
    Status  : Script written; blocked by BeeGFS inode limit on scratch
    Fix     : Clean VirtualFlow output files → rerun

  VirtualFlow configuration:
    Dir     : /scratch/ulg/gigambd/onsekuye/virtualflow/
    Control : workflow/control/all.ctrl
    Current : docking_scenario_names=CGCP_NSP12-NSP7 (single interface)
    Target  : All 9 interfaces as colon-separated scenarios

  Receptor PDBQT files (prepared):
    rtc-screening/receptors/receptor_NSP12-NSP7.pdbqt  ✅
    rtc-screening/receptors/receptor_NSP12-NSP8.pdbqt  ✅
    rtc-screening/receptors/receptor_NSP9-NSP12.pdbqt  ✅
    [6 remaining: pending VF setup completion]

=======================================================================
SECTION F — DOCKING BOX COORDINATES (all 9 interfaces)
=======================================================================

  Interface         Center (X, Y, Z)              Size (X, Y, Z)
  ─────────────────────────────────────────────────────────────────
  NSP12-NSP7        100.015, 89.131, 106.015      32.235×58.39×54.642
  NSP12-NSP8         98.660,121.710, 110.810      52.0×52.0×52.0
  NSP9-NSP12        134.000,166.120, 171.670      44.0×44.0×44.0
  NSP10-NSP16        75.618, 10.689,  15.511      28.363×32.885×42.778
  NSP7-NSP8          -5.780,-13.640, -14.660      34.0×34.0×34.0
  NSP10-NSP14        -4.776,  7.298, -25.886      50.0×50.0×50.0
  NSP13-Helicase    -30.151, 14.648,  -9.240      46.0×46.0×36.0
  NSP12-NSP13       198.500,194.000, 159.260      24.0×24.0×24.0  ← CORRECTED
  NSP15             -70.407, 44.044, -15.772      52.0×52.0×50.0
  exhaustiveness=16, num_modes=9, energy_range=3

=======================================================================
CURRENT STATUS (2026-04-04)
=======================================================================

  CGCP Phase 2    : COMPLETE ✅ — all 9 interfaces, all 8 steps
  NIC5 Run 2      : Tier1 10M — 2 tasks remaining (91, 93)
  Top hit         : -9.240 kcal/mol (NSP12-NSP7)
  VirtualFlow     : PENDING — inode quota resolution needed
  Next actions    :
    1. Wait for Run 2 completion → consolidate hits
    2. Fix inode limit → complete VF multi-interface setup
    3. Analyse hits: PAINS filter, Lipinski, cluster top 50
    4. Write manuscript Methods section

---

## Entry 057 — Pharmacophore threshold correction (all interfaces)
## Date: 2026-04-04

### Trigger
ChimeraX interface analysis of NSP7-NSP8 revealed 3 genuine hotspots
(ARG96-MET75/LEU76, PHE92-MET75, ASN100/LEU103-PHE49) absent from
CGCP-NSP7-NSP8-v1. Root cause investigation identified two pipeline bugs.

### Bugs fixed

**Bug 1 — Conservation threshold too strict (cons>=0.800)**
Original threshold excluded residues with cons=0.600 (moderate) even
when composite score was high (>0.600). PPI interfaces do not require
identical conservation across all 5 coronavirus species — structural
conservation at moderate sequence identity is biologically expected.
Fix: lowered to cons>=0.600, comp>=0.600 for 5 interfaces.

**Bug 2 — Anchor decision field not written**
Step 6 identified anchor residues correctly but wrote 'INCLUDE' instead
of 'ANCHOR' to the decision field for NSP12-NSP8 (anchor_primary/
anchor_secondary feature names not caught by 'anchor' string check).
Fix: is_anchor() now catches all anchor feature variants.

**Bug 3 — Salt bridge anchor underscored by composite**
NSP12-LYS332 (primary salt bridge vs ASP99, ChimeraX HOTSPOT #1)
comp=0.508 — just below threshold. Composite formula
(0.40×contacts + 0.30×BSA + 0.30×conservation) does not weight
ionic interactions appropriately. Fix: manual INCLUDE with documented
rationale. Future pipeline improvement: add salt bridge bonus term.

### Interfaces corrected

| Interface      | Old candidates | New candidates | Key recovery |
|----------------|---------------|----------------|--------------|
| NSP7-NSP8      | 6             | 16             | ARG96 (HOTSPOT#1) |
| NSP12-NSP8     | 19            | 24             | LYS332 anchor fix |
| NSP9-NSP12     | 20            | 22             | VAL231, THR225 |
| NSP10-NSP16    | 10            | 12             | LEU28, TYR79 |
| NSP10-NSP14    | 19            | 21             | THR21, THR5 |

### Interfaces confirmed clean (no missed hotspots)
NSP12-NSP7 (8), NSP13-Helicase (19), NSP12-NSP13 (7), NSP15 (20)

### Impact on screening
Receptor PDBQT and docking box coordinates: UNCHANGED
Post-docking pharmacophore filter: UPDATED (broader contact set)
Manuscript Methods: threshold rationale updated to cons>=0.600

### Lesson learned
Always cross-validate CGCP pharmacophore output against ChimeraX
heavy-atom contact analysis before proceeding to virtual screening.
Add this as a mandatory Step 8.5 in future pipeline runs.

---

## Entry 058 — Final pharmacophore summary (all 9 interfaces)
## Date: 2026-04-04

All 9 pharmacophore JSONs normalised to v2 structure.
ChimeraX cross-validation complete. Pipeline ready for screening.

| Interface       | Anchor           | PDB   |  N  | E1 | E2 | E3 | cons≥ |
|-----------------|------------------|-------|-----|----|----|----|----|
| NSP12-NSP7      | PHE440/NSP12     | 7C2K  |   8 |  6 |  1 |  1 | 0.800 |
| NSP12-NSP8      | LEU387+LYS332    | 7C2K  |  24 |  6 | 11 |  7 | 0.600 |
| NSP9-NSP12      | ARG733/NSP12     | 8SQK  |  22 |  5 | 12 |  5 | 0.600 |
| NSP10-NSP16     | LYS76/NSP10      | 6W4H  |  12 |  5 |  6 |  1 | 0.600 |
| NSP7-NSP8       | PHE92/NSP8       | AF3   |  16 |  6 |  8 |  2 | 0.600 |
| NSP10-NSP14     | HIS80/NSP10      | 7DIY  |  21 |  5 | 11 |  5 | 0.600 |
| NSP13-Helicase  | LYS414/NSP13a    | 7NIO  |  19 |  5 |  9 |  5 | 0.600 |
| NSP12-NSP13     | TYR903/NSP12     | 7RDY  |   7 |  4 |  3 |  0 | 0.800 |
| NSP15           | ASP40/NSP15a     | 9HH5  |  20 |  6 | 10 |  4 | 0.600 |
| **TOTAL**       |                  |       | **149** | | | | |

Notes:
- NSP12-NSP8: dual anchor (LEU387 hydrophobic + LYS332 salt bridge)
- NSP7-NSP8: AF3 ModeB receptor; ARG96 hotspot restored (was missing in v1)
- NSP12-NSP7, NSP12-NSP13: cons>=0.800 retained (pan-coronavirus interfaces)
- All others: cons>=0.600 (moderate conservation biologically justified for PPIs)

Entry 060 — Docking Box Verification: All 9 Interfaces Corrected
Date: 2026-04-12
Phase: 4 — Virtual Screening (pre-setup)
Script: CGCP/scripts/phase-2/verify_docking_boxes.py

## What
Ran systematic docking box verification across all 9 interfaces before
VFUparr setup. Script reads step-06 assessment TSVs (ANCHOR+INCLUDE residues),
extracts Cα coordinates from 03-virtual-screening receptor PDB files, computes
true bounding box + 10Å buffer, and compares to v2 box coordinates.

## Key finding
All 9 v2 boxes failed coverage check. Root causes:
- NSP12-NSP7, NSP12-NSP8: v2 boxes calculated from E1 centroid only, not all residues
- NSP10-NSP14: v2 box severely undersized (93k vs 227k ų — 2.4× too small)
- NSP15, NSP12-NSP7: large center displacement (13.0Å and 22.8Å respectively)
- NSP9-NSP12, NSP10-NSP16, NSP7-NSP8: sub-2Å gaps (within Vina grid spacing but corrected)

## E2 coverage confirmed
NSP12-NSP7 E2 centroid (GLU431 salt bridge): 10.5Å margin inside corrected box ✅

## v3 Docking Boxes (use for VFUparr)
| Interface      | CENTER-X   | CENTER-Y   | CENTER-Z   | SIZE-X | SIZE-Y | SIZE-Z |
|----------------|------------|------------|------------|--------|--------|--------|
| NSP12-NSP7     |  94.401    |  73.209    | 121.340    |  32.0  |  46.0  |  30.0  |
| NSP12-NSP8     |  95.325    | 117.201    | 110.709    |  66.0  |  50.0  |  46.0  |
| NSP9-NSP12     | 134.504    | 168.078    | 175.149    |  46.0  |  40.0  |  48.0  |
| NSP10-NSP16    |  74.163    |  22.930    |  17.098    |  32.0  |  44.0  |  38.0  |
| NSP7-NSP8      |  -9.252    | -10.325    | -13.930    |  34.0  |  40.0  |  32.0  |
| NSP10-NSP14    |  -7.499    |   4.093    | -19.631    |  58.0  |  56.0  |  72.0  |
| NSP13-Helicase | -32.205    |  12.718    |  -6.774    |  42.0  |  42.0  |  42.0  |
| NSP12-NSP13    | 200.254    | 194.151    | 156.838    |  30.0  |  28.0  |  26.0  |
| NSP15          | -59.490    |  39.441    | -21.127    |  34.0  |  52.0  |  52.0  |

## Outputs
- CGCP/02-deep-dive/box-verification/verify_docking_boxes_report.tsv
- CGCP/02-deep-dive/box-verification/corrected_boxes_vfuparr.txt
- CGCP/02-deep-dive/box-verification/Fig_BoxVerification.png

Status: ✅ Complete — v3 boxes validated, ready for VFUparr 9-interface setup
Next: Clone VFUparr, set up 9 interface directories, configure all.ctrl per interface

Entry 061 — Filtering Strategy: ADMET and Toxicity Considerations
Date: 2026-04-12
Type: Scientific decision / pipeline note

## Filtering roles in the CGCP pipeline

Three distinct filtering stages:

1. **Pre-docking filter** (current): reduces 1.6B → ~225M Tier2 compounds
   - Criteria: PPI_modulators flag, logP ≤3.5, Lipinski, QED ≥0.4, PAINS
   - Purpose: computational efficiency + PPI chemotype enrichment

2. **Post-docking pharmacophore filter** (CGCP-specific): keeps only compounds
   engaging E1+E2+E3 simultaneously
   - Purpose: ensures binding at the interface, not elsewhere on receptor

3. **ADMET/toxicity filter** (Stage 2 — post-docking, NOT yet implemented):
   Apply to top 50-100 hits per interface before experimental validation
   - hERG cardiotoxicity
   - Hepatotoxicity / reactive metabolites
   - Mutagenicity / genotoxicity (Ames predictors)
   - Structural alerts beyond PAINS
   
## Recommended tools for Stage 2 ADMET
| Tool       | What it predicts                  | Access        |
|------------|-----------------------------------|---------------|
| SwissADME  | ADMET, BBB, CYP, bioavailability  | Free web      |
| pkCSM      | hERG, hepatotox, mutagenicity     | Free web      |
| Toxtree    | Structural alerts, Cramer class   | Free desktop  |
| ProTox-3   | Oral toxicity endpoints           | Free web      |

## Decision
- Current screening proceeds with PAINS + Lipinski only
- Full ADMET profiling deferred to post-docking hit analysis (top 50/interface)
- DDT manuscript Methods section must explicitly mention ADMET profiling

Status: ✅ Documented — to be implemented in Phase 5 hit analysis

---

Entry 062 — Current Pipeline Progress (Session: 2026-04-12)
Type: Progress update

## Receptor PDBQT Status — ALL 9 READY ✅

| Interface         | File                          | Size  | Status                          |
|-------------------|-------------------------------|-------|---------------------------------|
| NSP12-NSP7        | receptor_NSP12-NSP7.pdbqt     | 564K  | ✅ Ready (Mar 10)               |
| NSP12-NSP8        | receptor_NSP12-NSP8.pdbqt     | 594K  | ✅ Ready (Mar 10)               |
| NSP9-NSP12        | receptor_NSP9-NSP12.pdbqt     | 795K  | ✅ Ready (Mar 10)               |
| NSP10-NSP16       | receptor_NSP10-NSP16.pdbqt    | 344K  | ✅ Fixed today (stripped 2 HETATM aromatic records causing kekulization failure) |
| NSP7-NSP8         | receptor_NSP7-NSP8.pdbqt      | 171K  | ✅ Ready (AF3 ModeB)            |
| NSP10-NSP14       | receptor_NSP10-NSP14.pdbqt    | 252K  | ✅ Ready                        |
| NSP13-Helicase    | receptor_NSP13-Helicase.pdbqt | 707K  | ✅ Ready                        |
| NSP12-NSP13       | receptor_NSP12-NSP13.pdbqt    | 942K  | ✅ Ready                        |
| NSP15             | receptor_NSP15.pdbqt          | 453K  | ✅ Ready (kekulization warning harmless) |

All receptors at: $GLOBALSCRATCH/rtc-screening/receptors/

## Docking Boxes — v3 FINAL ✅
All 9 interfaces corrected from E1-centroid-only (v2) to full pharmacophore 
residue bounding box + 10Å buffer. Verified in previous session (Entry 060).

## NIC5 Quota Status ✅
- Chunk files: 101,220/500,000 (20%) — within limits
- Run2 NSP12-NSP7 scores preserved: 825,892 compounds
- Top 241 poses saved

## VFUparr Setup — PENDING ⏳
- setup_cgcp_vfuparr.sh ready at:
  ~/projects/rtc-pan-coronavirus/CGCP/scripts/phase-2/setup_cgcp_vfuparr.sh
- Needs transfer to NIC5 and execution:
  scp ~/projects/rtc-pan-coronavirus/CGCP/scripts/phase-2/setup_cgcp_vfuparr.sh nic5:/scratch/ulg/gigambd/onsekuye/
  bash $GLOBALSCRATCH/setup_cgcp_vfuparr.sh

## Immediate Next Steps
1. [ ] Transfer and run setup_cgcp_vfuparr.sh on NIC5
2. [ ] Pilot test: NSP12-NSP7, 10 tasks (sbatch --array=1-10 submit.sh)
3. [ ] If pilot OK: submit all 9 interfaces full run (225M × 9)
4. [ ] Stage 2 ADMET on top hits after docking completes (Entry 061)

Status: ✅ All receptors ready — VFUparr setup is the immediate blocker

---

Entry 063 — VFUparr is not VirtualFlow: pipeline rebuilt on VFVS (Session: 2026-12-27)
Type: Method correction + new script

## Finding — the tool we were using is a fork, not VirtualFlow

Read the whole of docs.virtual-flow.org (~30 pages; the site publishes an
`llms.txt` index that maps all of it). The VirtualFlow GitHub org holds five
repos: **VFVS**, **VFLP**, **VFTools** — the actual VirtualFlow — plus **VFU**
and **VFUparr**, described as "a streamlined version of VirtualFlow that
combines VFVS and VFLP".

`setup_cgcp_vfuparr.sh` (Entry 062) was built on VFUparr. The differences are
not cosmetic:

| | VFVS (real VirtualFlow) | VFUparr (Entry 062) |
|---|---|---|
| Ligand input | Hierarchical tar.gz collections | One flat SMILES file, `SMILES,ID` |
| Ligand prep | Separate (VFLP), pre-done | Inline, re-done every run |
| Output | Tar archive per collection | Loose `OUTPUT_*.txt` + pose files |
| Config | `all.ctrl` + per-scenario `config.txt` | Single flat `all.ctrl` |
| Interfaces | Native multi-scenario | One directory per interface |

**This is the root cause of the inode problem.** VFUparr writes loose
per-ligand files — the pattern behind `04-hits/CGCP_run2_tier2_10M/`
(3.46 M .pdbqt). At 225 M × 9 no filesystem survives it.

It also matters for FRIA-B1: the proposal promises VirtualFlow and names
Gorgulla as collaborator. VFUparr is a third-party fork.

## The architecture that fixes it

VFVS ligand databases are a 6-level hierarchy — metatranche (2 letters) →
tranche → **collection (a tar.gz holding thousands of ligands)** → ligands.
With `outputfiles_level=collection`, output is one archive per collection.
A 10^8-compound screen costs ~10^4 inodes instead of ~10^8.

## Two further corrections

1. **Enamine REAL ships ready-to-dock in VirtualFlow format** (1.4 B molecules,
   prepared with VFLP) from https://virtual-flow.org/real-library, with a
   collection-lengths file. Library subsetting is a `grep` on that file into
   `tools/templates/todo.all`. **Scripts 12 and 13 (our own RDKit/Meeko
   conversion) are not needed for the production screen.**

2. **Exhaustiveness was an order of magnitude too high.** Entry 062 used 8
   (script 15 uses 16). FRIA-B1 Fig. 2 specifies QuickVina2 at
   **exhaustiveness 1** — deliberately, because VFVS has a *multistaging*
   feature: cheap first pass over the full library, then re-dock top hits at
   higher exhaustiveness / more replicas. 225 M × 9 at exhaustiveness 8 is
   ~2 billion high-cost dockings and is not feasible.

## New script — setup_cgcp_vfvs.sh

`CGCP/scripts/phase-2/setup_cgcp_vfvs.sh` (389 lines), replaces
`setup_cgcp_vfuparr.sh`. Syntax-checked; its `all.ctrl` patcher is unit-tested
(rewrites existing keys, fails loudly on an absent key rather than appending
one the workflow would ignore). **Not yet run — needs NIC5.**

- **One workflow, 9 docking scenarios** (not 9 workflows): VFVS docks each
  ligand under every scenario, so the library is traversed and decompressed
  once for all 9 interfaces, not nine times. One todo list, one `vf_report.sh`.
- `outputfiles_level=collection` — the inode fix.
- `STAGE=1` (default): qvina02, exhaustiveness 1, 1 replica.
  `STAGE=2`: vina, exhaustiveness 16, 3 replicas.
- v3 boxes carried over unchanged from Entry 060.
- Refuses to run if `output-files/complete/` is non-empty, because
  `vf_prepare_folders.sh` **deletes** `output-files/` and `workflow/`.
- Docking binaries ship bundled in `tools/bin` (all but ADFR) — no build step.

## Gotchas recorded from the docs

- Paths in `config.txt` must be **relative to `tools/`** — VirtualFlow launches
  every docking program from there.
- Keep the `cpu` line in each config; VFVS overwrites its value with
  `cpus_per_queue`.
- The `vf_start_jobline.sh` submission delay is not cosmetic: too short and
  concurrent joblines **corrupt the central task list**. Derive it by grepping
  job logs for "The todo lists for the queues" and averaging the refill time.
- The official troubleshooting page is empty ("Will be added with feedback from
  future users") — there is no documented inode guidance because the
  architecture is meant to prevent the problem.
- "VirtualFlow 2.0", cited in the FRIA-B1 proposal, may not be public: the docs
  are `documentation-vf1` throughout and the VFVS repo shows only branch
  `vfvs-1` (updated Aug 2025). Confirm with Gorgulla before relying on it.
- Docs MCP server added to `~/projects/.mcp.json` as `virtualflow-docs`
  (https://docs.virtual-flow.org/documentation-vf1/~gitbook/mcp).

## Immediate Next Steps
1. [ ] Download Enamine REAL in VirtualFlow format + `length.all` to
       `$GLOBALSCRATCH/rtc-screening/enamine/real-vf/`
2. [ ] Verify `SLURM_ACCOUNT` is the real CECI project account (carried over
       from Entry 062, where it was already flagged "adjust if needed")
3. [ ] Transfer and run: `bash setup_cgcp_vfvs.sh` (small `TRANCHE_FILTER=^AA`)
4. [ ] Dry run: `./vf_start_jobline.sh 1 1 templates/template1.slurm.sh false 1`
5. [ ] One live jobline, confirm a collection completes, then scale out
6. [ ] Stage 2 re-dock of stage-1 hits, then ADMET (Entry 061)

## Superseded
- Entry 062 "VFUparr Setup — PENDING": do not run `setup_cgcp_vfuparr.sh`.
- `setup_cgcp_vfuparr.sh` kept for history only.

Status: ⏳ Script ready, unrun — Enamine REAL in VF format is the new blocker

---

Entry 064 — INCIDENT: job array 10642398 crashed two NIC5 compute nodes (Session: 2026-12-27)
Type: Incident report + root cause + mitigations
Severity: HIGH — sysadmin-reported, two nodes crashed, a third killed manually

## What happened

Email from Dave (NIC5 sysadmin) regarding job array **10642398**,
`/scratch/users/o/n/onsekuye/cgcp-vfuparr/NSP12-NSP7/submit.sh`, 3 jobs:

> "It launches much more processes/threads than the --cpus-per-task=4 you
> reserve for it. And unfortunately it crashed 2 compute nodes and I killed
> the third."

`top` on nic5-w041 showed:
- load average **127.67** on a 64-core node (~2x oversubscribed)
- **966 tasks**, 39 running, 2 zombies
- swap **fully consumed**: 3904.1 of 3906.2 MiB used
- nearly every `vina` / `obabel` / `obenergy` process in **D state**
  (uninterruptible I/O wait) — this is why the nodes stopped responding

## Root cause — three stacked amplifiers

1. **Unbounded worker pool.** PIDs 1157695–1157758 are *exactly 64* `python3`
   processes, matching the node's core count. VFUparr's `dataset_calc.py`
   sized its multiprocessing pool from `os.cpu_count()` / `Pool()` with no
   argument — i.e. from the hardware it could see, not from the allocation.
   SLURM's cgroup caps *which cores may be used*, not *how many processes may
   be spawned*, so 64 workers timeshared 4 reserved cores.
2. **Vina's thread default.** Each worker spawned `vina`. AutoDock Vina uses
   every detected core unless its `cpu` option is set; the VFUparr `all.ctrl`
   generated by `setup_cgcp_vfuparr.sh` had no `cpu` key at all.
3. **Array packing.** 3 array tasks landed on one node: 3 x 64 ~ 192 workers
   against 4 reserved cores.

`submit.sh` was configured `--array=1-999`, so the remaining queued tasks were
live node-killers until the array was cancelled (`scancel 10642398`).

NOT a quota problem and NOT the inode issue of Entry 063 — a separate failure
mode. Entry 063 fixes filesystem metadata load; this entry fixes CPU
oversubscription. Both originate in VFUparr.

## Why VFVS closes this by construction

- VFVS launches exactly `queues_per_step` queues of `cpus_per_queue` CPUs —
  an explicit bounded number. It never asks the hardware how parallel to be.
- VFVS writes `cpu = <cpus_per_queue>` into every docking `config.txt`, so Vina
  cannot grab the node. The VFVS docs require the `cpu` key to be present and
  overwrite its value from the control file.

Both amplifiers 1 and 2 are therefore structural, not configuration, fixes.

## Mitigations applied to setup_cgcp_vfvs.sh

- **Pilot geometry reduced to 4/4/1** (`CPUS_PER_STEP` / `QUEUES_PER_STEP` /
  `CPUS_PER_QUEUE`), the footprint the crashed job was *supposed* to have.
  Was 64/64/1 — a full node, inappropriate while under sysadmin scrutiny.
  Env-overridable to scale up after verification.
- **Hard guard, tested and firing:**
  `QUEUES_PER_STEP * CPUS_PER_QUEUE == CPUS_PER_STEP` or the script aborts,
  citing array 10642398. Also aborts if `CPUS_PER_STEP > 64`.
- **`tempdir_default` / `tempdir_fast` moved off `/tmp` and `/dev/shm`** to
  `$SCRATCH/vf_tmp` (Entry 063 / Entry 039). The swap column above shows memory
  was already the binding constraint, so a RAM-backed temp dir was a live risk.
- **`SCRATCH` now honours `$GLOBALSCRATCH`** and aborts if absent.
- Default `SLURM_ACCOUNT` changed `ulg` -> `ceci`, matching what actually ran.

## Verification protocol before any scale-up

1. `scancel 10642398` — done before anything else
2. Reply to Dave with the root cause (precision is what de-escalates)
3. One job, 4 CPUs, `TRANCHE_FILTER=^AA`
4. `squeue -u $USER` to get the node, then `ssh <node>` and
   `top -b -n1 -u $USER | grep -c vina` — must be **exactly 4**
5. Confirm to Dave, then scale out

## Open questions
- [ ] **`/scratch/users/o/n/onsekuye` (Dave's email) vs
      `/scratch/ulg/gigambd/onsekuye` (all scripts here)** — which is current?
      If the path moved, earlier outputs may be gone.
- [ ] `dataset_calc.py` was never read — it exists only on NIC5. The 64-worker
      diagnosis is inferred from PID count matching core count exactly. Strong,
      but confirm by reading the file.
- [ ] Were nodes nic5-w041 + 2 others affected, and is any sanction pending?

Status: ❌ Incident open — array cancelled, VFVS mitigations in place, awaiting
sysadmin reply and a verified 4-CPU pilot before any further submission
