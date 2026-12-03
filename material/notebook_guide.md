# Notebook guide: `KG_omics_practical.ipynb`

Reference for instructors and teaching assistants. It walks through the notebook section by section: what each step does, the objects it creates, the parameters that matter, and answers to questions students tend to ask.

**One-line summary:** sepsis serum proteomics + metabolomics → cross-omics correlation network → Biolink-typed knowledge graph (data layer + knowledge layer) → graph queries and analyses → export → optional Neo4j + Cypher.

---

## Overview

| Part | What happens | Main objects created |
|---|---|---|
| 0 · Setup | packages, configuration, helpers | `fetch()`, `bh()`, parameters |
| 1 · Load | 4 tables downloaded, samples aligned, protein IDs parsed | `prot_raw`, `met_raw`, `met_ann`, `meta`, `samples`, `prot`, `met` |
| 2 · Network | preprocessing, Spearman correlations, plain network | `P_log`, `M_log`, `P`, `M`, `top_p`, `top_m`, `pairs`, `corr_edges`, `G_data` |
| 3 · KG | schema, nodes with identifiers, data edges, clinical layer, KEGG, chemical classes, STRING, export | `kg` (with `kg.G`), `node_of`, `met_ids`, `diff`, `lab_df`, output files |
| 4 · Analysis | Q1–Q6: knowledge-supported correlations, hubs, modules, group enrichment, paths, link prediction | `G`, `U`, `C`, `support`, `hubs`, `comms`, `pred` |
| 5 · Take-aways | summary | – |
| 6 · Neo4j (optional) | install/connect, bulk load, Cypher queries | `driver`, `QUERIES` |

The schema figure at the top of the notebook (`figures/kg_metagraph.png`) comes from one run with the default settings: about 931 proteins, 1,004 metabolites, 342 pathways, 15 chemical classes, 5 lab values and 3 cohorts.

---

## 0 · Setup

* **Packages:** everything is preinstalled in Colab; the first cell only makes sure `networkx >= 3.0` (Louvain communities are built in).
* **Configuration cell:** all tunable parameters.

| Parameter | Default | Meaning |
|---|---|---|
| `DATA_BASE` | processed tables on GitHub | where the four TSV files are downloaded from (can be overridden with the `KG_DATA_BASE` environment variable) |
| `USE_ONLINE_APIS` | `True` | `False` = no KEGG/STRING calls (only cached answers and the annotation table) |
| `MAX_MISSING` | 0.35 | drop features missing in more than 35% of patients |
| `TOP_N` | 200 | most variable proteins and metabolites used for the correlation network |
| `CROSS_FDR`, `CROSS_RHO` | 0.20, 0.45 | thresholds for protein–metabolite edges |
| `WITHIN_FDR`, `WITHIN_RHO` | 0.01, 0.70 | thresholds for protein–protein and metabolite–metabolite edges |
| `CLIN_FDR`, `CLIN_RHO` | 0.05, 0.40 | thresholds for molecule–lab value edges |
| `CONTRAST` | (`CRKP`, `CSKP`) | groups compared for the cohort edges |
| `DIFF_P`, `DIFF_LFC` | 0.05, 0.5 | nominal p-value and minimum absolute log2 fold change for a cohort edge |
| `LAB_COLUMNS` | CRP, procalcitonin, creatinine, platelet count, neutrophil/lymphocyte ratio | lab values brought into the KG (only those present in the metadata are used) |
| `STRING_MIN_SCORE` | 700 | STRING combined score (0–1000), 700 = high confidence |
| `SEED` | 42 | seed for layouts, Louvain, permutations and the hold-out split |

* **`fetch(url, data=None)`**: GET (or POST if `data` is given) with retries and a disk cache in `kg_omics_results/cache/`. Returns the text, or `None` on failure. Re-running the notebook re-uses cached answers.
* **`bh(p)`**: Benjamini–Hochberg FDR correction, NaN-safe.

---

## 1 · Load the omics data

* **Files:** `protein_groups_matrix.tsv` (protein groups × runs, MaxLFQ), `metabolite_matrix.tsv` (metabolites × injections), `metabolite_annotation.tsv` (class, formula, HMDB/ChEBI/KEGG/PubChem IDs, `kegg_map`), `sample_metadata.tsv` (one row per patient, `group` + lab values).
* **Sample alignment:** only columns that are patients in the metadata are kept, so QC injections drop out. The proteomics software spelled CRKP as `CPKP`; `matching_samples()` and the `rename` dictionary handle that. Expected result: 45 patients.
* **Protein identifiers:** a protein group such as `Q9NZL9;Q9NZL9-2` gets the **first UniProt accession** as identifier (`UniProtKB:Q9NZL9`) and the **first gene symbol** as name (`MAT2B`). If there is no gene symbol, the accession is used as the name. Duplicated identifiers are dropped.
* **Metabolites** are indexed by name (`met`) and matched to the annotation table by name later.

**Typical questions**
* *Why only the first accession?* A protein group means the peptides cannot distinguish those proteins. Taking the leading accession is the common convention; it is a simplification worth mentioning.

---

## 2 · From tables to a network

### 2.1 Preprocessing (`prepare()`)
1. Transpose to samples × features, convert to numbers.
2. **log2** (values ≤ 0 become missing).
3. Drop features missing in > `MAX_MISSING` of patients.
4. Impute remaining gaps with the **feature minimum** (assumes missing = below detection).
5. Drop constant features.

Outputs: `P_log`, `M_log` (log2), `P`, `M` (z-scored). `top_p`, `top_m` are the `TOP_N` features with the highest **variance on the log2 scale** (variance after z-scoring is always 1, so selection is done before). All QC-passing features stay in the KG as nodes; only the top features enter the correlation network.

### 2.2 Correlation network
* Spearman correlation on the 400 selected features × 45 patients (`stats.spearmanr` on the whole matrix).
* All pairs go into `pairs`, labelled `cross` (protein–metabolite) or `within` (same layer). **BH correction is done separately** for the two kinds.
* Edges kept in `corr_edges` with the thresholds above; the cell also prints how many cross-omics edges survive at FDR 5/10/20%.
* `G_data` is a plain `networkx.Graph`: nodes are strings, edges carry `rho`, `padj`, `kind`. The plot shows the largest component (orange = protein, magenta = metabolite; red = positive, blue = negative edges) and the degree distribution.

**Typical questions**
* *Why Spearman?* Rank-based, robust to outliers and non-linear monotonic relationships, common for omics.
* *Why different thresholds?* Within-layer correlations are much more frequent (e.g. immunoglobulins, lipids of the same class); stricter thresholds avoid a hairball. Cross-omics edges are the interesting ones, so the threshold is lenient (exploratory).
* *Does a correlation mean an interaction?* No: that is the point of the "Stop and think" cell. Correlation can come from shared regulation, a common cause (disease severity), or technical effects. In this dataset **samples were injected group by group**, so instrument drift is confounded with group.

**Exercise 1:** change `CROSS_FDR` to 0.05 and see the edge count drop. Message: thresholds are a choice; store statistics on edges and filter later.

---

## 3 · From a network to a knowledge graph

### 3.1 Schema and the `KnowledgeGraph` class
* Node categories follow Biolink; each has a short **label** used in plots and Neo4j:

| label | Biolink category | identifier |
|---|---|---|
| Protein | `biolink:Protein` | `UniProtKB:…` |
| SmallMolecule | `biolink:SmallMolecule` | `CHEBI:` › `HMDB:` › `KEGG.COMPOUND:` › `PUBCHEM.COMPOUND:` › local `SEPSIS.METABOLITE:…` |
| Pathway | `biolink:Pathway` | `KEGG.PATHWAY:hsa…` |
| ChemicalClass | `biolink:ChemicalEntity` | `CLASS:…` (local) |
| Cohort | `biolink:Cohort` | `COHORT:Con/CSKP/CRKP` |
| ClinicalAttribute | `biolink:ClinicalAttribute` | `LAB:…` |

* `KnowledgeGraph` wraps a `networkx.MultiDiGraph` (several edges allowed between the same pair).
  * `add_node(id, category, name, **props)`: adds a node or merges properties into an existing one (never duplicates).
  * `add_edge(subject, predicate, object, source, **props)`: edge key = `predicate|source`, so the same fact from the same source is not added twice; every edge has `primary_knowledge_source`.
  * `nodes_df()`, `edges_df()`: KGX-style tables; `summary()`: counts per label and per (subject label, predicate, object label).
* `THIS_STUDY = "infores:this-study"` marks edges computed from our own data, so they can always be separated from database knowledge.

### 3.2 Molecule nodes
* All QC-passing proteins and metabolites become nodes (`in_network` property says whether they are in the correlation network).
* Metabolite identifier = first available in the order ChEBI › HMDB › KEGG › PubChem; the others are stored in `equivalent_identifiers` (pipe-separated). No identifier → local `SEPSIS.METABOLITE:<name>`. If two metabolite names map to the same identifier (e.g. isomers), both get local IDs so they stay separate nodes.
* `node_of` maps matrix names to KG node ids; `met_ids` and `met_xrefs` keep the metabolite mappings.
* Many metabolites have only a local identifier: the annotation table covers only part of the panel. This is normal in metabolomics and is a good discussion point (identifiers are the glue).

### 3.3 Correlation edges
Every row of `corr_edges` → `biolink:positively_correlated_with` or `biolink:negatively_correlated_with`, with `rho`, `padj`, `edge_layer`. Stored with a direction (first feature → second) because the graph is directed, but the meaning is symmetric.

### 3.4 Clinical layer
* **Cohort edges:** Mann–Whitney U test **CRKP vs CSKP** on log2 values for **all** QC-passing features; `log2FC` = difference of means. Molecules with nominal p < 0.05 and |log2FC| ≥ 0.5 get `biolink:associated_with` → the cohort where they are **higher**. `p`, `padj`, `log2FC`, `contrast` are stored on the edge. The filter uses nominal p (exploratory); the printout also says how many pass FDR < 10%. `diff` holds all test results.
* **Lab value edges:** Spearman correlation between each network feature and each lab value (patients with a value only, at least 15); BH per lab value; FDR < 0.05 and |rho| ≥ 0.4 → positive/negative correlation edge to `LAB:<column>`. `lab_df` holds all results.

### 3.5 KEGG pathways
Four calls to the KEGG REST API:
1. `list/pathway/hsa`: human pathway names.
2. `conv/hsa/uniprot`: UniProt accession → KEGG human gene.
3. `link/pathway/hsa`: gene → pathway.
4. `link/pathway/cpd`: compound → reference pathway (`map…`).

* `kegg_pairs()` parses the two-column answers whatever the column order.
* **Overview maps** (IDs `011xx`, `012xx`, e.g. "Metabolic pathways") are excluded: they connect almost everything and would dominate every analysis.
* Compound pathways are kept only if the pathway exists in human (`hsa` version of the `map` number).
* **Fallback:** if KEGG is unreachable, metabolites get pathways from the `kegg_map` column of the annotation table (edges marked `infores:kegg-via-annotation`), pathway names are then generic ("KEGG pathway 00640") and proteins get no pathways. `KEGG_LIVE` tells you which situation you are in.

### 3.6 Chemical classes
`class_i` from the annotation table → `ChemicalClass` node; metabolite → `biolink:member_of` → class.

### 3.7 STRING
* Only **network proteins** are sent (gene symbols, POST to the STRING API, human, score ≥ `STRING_MIN_SCORE`).
* Interactions are mapped back to KG proteins by gene symbol → `biolink:interacts_with` with `score` (0–1). STRING scores are functional associations (not only physical binding).
* If STRING is unreachable, the notebook continues with 0 interaction edges.

### 3.8 Summary and metagraph
`kg.summary()` prints counts; `plot_metagraph()` draws node labels with counts and edge types with counts (correlations merged as `+n / −m`, `↻` = edges between nodes of the same label). This is the same figure as at the top of the notebook.

### 3.9 Export (folder `kg_omics_results/`)
* `kg_nodes.tsv`, `kg_edges.tsv`: KGX-style tables (one row per node / edge, all properties as columns).
* `kg.graphml`: for Cytoscape or Gephi (non-scalar properties converted to strings).

**Exercise 2:** add UniProt subcellular locations as `Location` nodes and `located_in` edges (UniProt REST, accessions endpoint). Shows that a new source = new category + new predicate + provenance. Most serum proteins are secreted; intracellular proteins in serum can point to tissue damage.

---

## 4 · Interrogating the knowledge graph

**Helpers**
* `G = kg.G`, `U = G.to_undirected(as_view=True)` (direction ignored for neighbourhoods and paths).
* `name(n)`: readable name. `find(text, label)`: nodes whose name contains `text`. `neighbours(n, label=None, predicate=None)`: neighbours in either direction, optionally filtered by node label and by a **substring** of the predicate (e.g. `"correlated_with"` matches positive and negative). `pathways_of(n)`: pathways of a molecule.

### Q1 · Knowledge-supported correlations
* Takes all protein–metabolite correlation edges; for each, checks whether protein and metabolite **share a KEGG pathway** (a triangle in the graph, i.e. a meta-path).
* **Null model:** keeps the same proteins and metabolites but shuffles which metabolite is paired with which protein (200 permutations) → expected fraction of shared pathways by chance and an empirical p-value.
* Table `support`: supported pairs with `rho` and the shared pathways.
* Talking point: a correlation that closes a triangle has a plausible mechanism; it is still not proof.

**Exercise 3:** MAT2B and S-adenosylmethionine (methionine cycle): connected metabolites, shared pathways, other measured proteins in those pathways. If MAT2B is not among the network proteins, increase `TOP_N` or pick another protein from the Q1 table.

### Q2 · Hubs
* `C`: correlation layer only (molecules), edge weight = |rho|.
* Degree and betweenness centrality (betweenness approximated with up to 300 sampled nodes, seeded).
* `hubs` table adds the cohort a hub is higher in and its KEGG pathways: the KG immediately annotates data-driven hubs.

### Q3 · Modules
* Louvain communities on `C` (weighted, seeded); modules with ≥ 5 members.
* `pathway_enrichment(members, background)`: hypergeometric test for every pathway touched by the members; **background = all molecules in `C`**; at least 2 hits; BH within the test. The summary shows each module's size, composition and top pathway.
* Note: Louvain is not deterministic across versions; module numbers can differ between runs or machines.

### Q4 · Pathways that separate CRKP from CSKP
* Members = molecules with an `associated_with` edge to each cohort; background = **all measured molecules in the KG** (proteins and metabolites together), i.e. a joint pathway analysis expressed as a graph query.
* Bar plots of −log10 p for each group.
* Caveat: cohort edges use nominal p-values and the run order is confounded with group; treat results as hypotheses.

### Q5 · From lab values to pathways
* `lab_to_pathways(lab)`: for every molecule correlated with a lab value, collect its pathways; pathways ranked by number of supporting molecules (meta-path ClinicalAttribute – Molecule – Pathway).
* `explain_path(source, target)`: shortest path in the undirected graph, printed with predicates, correlations and sources. The shortest path can use **any** edge type; it is an explanation candidate, not the only route.

### Q6 · Link prediction
* Score for metabolite *m* and pathway *w*: sum of |rho| over correlated neighbours of *m* that are in *w* (guilt by association / weighted common neighbours).
* **Evaluation:** 20% of the known metabolite → pathway edges (network metabolites only) are hidden; for each hidden edge, check whether the hidden pathway is ranked first. Compared with a random choice among the candidate pathways.
* **Predictions:** top-2 pathways for network metabolites without any pathway, with the neighbours that support them (`evidence`).
* Talking point: simplest form of link prediction; graph embeddings and GNNs (lecture) generalise the same idea.

### Neighbourhood plot
`draw_neighbourhood(center, k=15)`: a molecule, its 15 strongest correlation partners (red = positive, blue = negative) and the knowledge attached (dashed: pathways, chemical classes; plus cohorts and lab values of the centre). Default centre: MAT2B if it is in the network, otherwise the top hub.

**Exercise 4:** chemical classes over-represented among metabolites correlated with CRP (hypergeometric test over `member_of` edges).

---

## 6 · Neo4j (optional)

* **`NEO4J_MODE`**: `None` (skip), `"local"` or `"aura"`.
  * **local:** installs Java 21 and Neo4j Community (`NEO4J_VERSION = "2026.06.0"`) inside the Colab VM, sets the password `kgomics2026`, starts the server and waits for the Bolt port (7687). Takes 2–3 minutes; the database disappears when the runtime stops. If the download fails (404), update `NEO4J_VERSION` from neo4j.com/deployment-center.
  * **aura:** a free Neo4j AuraDB instance; the notebook asks for URI, user and password. Aura has a browser UI to see the graph.
* **Loading (`load_into_neo4j`)**:
  * a uniqueness constraint on `id` for every label;
  * nodes with `UNWIND … MERGE (n:Label {id}) SET n += properties`, in batches of 1000;
  * relationships grouped by (subject label, type, object label); the type is the Biolink predicate in Neo4j style (`biolink:participates_in` → `PARTICIPATES_IN`); `MERGE` on `primary_knowledge_source`, so re-running does not duplicate edges.
* **Queries** (`QUERIES`, run with `cypher(query)`): Q1 shared-pathway correlations, Q2 hubs, Q4 pathways of molecules higher in CRKP, Q5 lab value → pathways, shortest path lab value → CRKP cohort.
* **Exercise 5:** chemical classes most correlated with proteins; protein pairs that both interact (STRING) and correlate.
* Last cell stops the local server.

---

## Frequently asked questions

| Question | Short answer |
|---|---|
| The numbers differ from the figure at the top / from my neighbour. | Counts depend on thresholds, API availability (KEGG/STRING versions change) and caching. Same settings + same cache = same numbers. |
| "KEGG reachable: False". | Network issue or KEGG rate limit. Re-run the KEGG cell after a minute; cached answers are reused. Without KEGG, proteins have no pathways and Q1/Q3/Q4 become thin. |
| STRING returns 0 edges. | Service unreachable or no high-confidence interactions among the network proteins; try `STRING_MIN_SCORE = 400`. |
| Why are many metabolites "local only"? | The annotation table covers only part of the panel; without a public ID they cannot be linked to databases. |
| Why are edges directed if correlation is symmetric? | The KG is a `MultiDiGraph` (needed for directed predicates such as `participates_in`); for symmetric predicates the direction is just storage order. Analyses use the undirected view `U`. |
| Is a shared pathway proof of mechanism? | No: it is supporting evidence that makes a correlation more plausible. The null model in Q1 says whether this happens more than by chance. |
| Can I trust the CRKP vs CSKP results? | Exploratory: small groups, nominal p-values, run order confounded with group. The original study also calls its findings preliminary. |
| How is this different from a normal enrichment analysis? | Same statistics, but members and annotations come from graph edges, so any edge type (correlation, cohort, lab value, module) can define the input set. |
| MAT2B is not in the network. | It is not among the `TOP_N` most variable proteins with these settings; increase `TOP_N` or use another protein. |
| Runtime is slow. | First run downloads KEGG lists (several MB) and calls STRING; later runs use the cache. Q1 permutations and betweenness are the slowest analysis steps. |
