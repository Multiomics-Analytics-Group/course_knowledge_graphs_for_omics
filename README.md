<p align="center">
  <a href="https://www.dtu.dk"><img src="https://github.com/Multiomics-Analytics-Group/course_knowledge_graphs_for_omics/raw/main/figures/dtu.png" alt="DTU" height="90"></a>
</p>

# 🕸️ Knowledge Graphs for Omics

Omics experiments measure thousands of molecules at once, but a table of numbers does not say how those molecules relate to each other, to pathways, to drugs or to disease. **Networks** and **knowledge graphs (KGs)** give that context: they connect measurements with what we already know, so the data can be queried, analysed and interpreted.

This 2-hour module is part of the DTU course **27200 Data-driven Bioengineering**. It combines a 1-hour lecture with a 1-hour hands-on session in which you build a knowledge graph from real proteomics and metabolomics data and use its structure to answer biological questions. The practical runs in **Google Colab**: no local installation is required.

The module builds on our course [**Multi-omics Data Analysis**](https://github.com/Multiomics-Analytics-Group/course_multi-omics_analysis), which uses the same sepsis cohort and was the reference for this module's structure and notebooks.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Multiomics-Analytics-Group/course_knowledge_graphs_for_omics/blob/main/notebooks/KG_omics_practical.ipynb)

## Keywords

knowledge graphs, networks, graph theory, multi-omics integration, proteomics, metabolomics, ontologies, Biolink model, KGX, Neo4j, Cypher, graph machine learning, Python, NetworkX

## 🎯 Learning objectives

By the end of the module you can:

1. **Explain** how networks represent and integrate omics data.
2. **Define** a knowledge graph and how it differs from a plain network.
3. **Name** the sources that feed a KG: databases, ontologies, unstructured text and experimental data, and the standards that hold them together (identifiers, Biolink, KGX).
4. **Build** a small KG programmatically from omics data.
5. **Query and analyse** its structure (paths, hubs, modules, enrichment, link prediction) to answer biological questions, optionally in a graph database.

## 🧫 The dataset

The hands-on uses publicly available serum proteomics and metabolomics from a sepsis cohort:

> He J, *et al.* Serum proteomic profiling of sepsis patients reveals a protein-based diagnostic model, with metabolomic insights into carbapenem-resistant *Klebsiella pneumoniae* infection. *Front Immunol.* 2026. [doi:10.3389/fimmu.2026.1818068](https://doi.org/10.3389/fimmu.2026.1818068)

The study characterised the host serum proteome and metabolome in carbapenem-resistant *K. pneumoniae* sepsis and built a protein panel to distinguish it from carbapenem-susceptible infection.

| Group | n | Description |
|---|---|---|
| Con | 15 | Culture-negative sepsis (controls) |
| CSKP | 15 | Sepsis caused by carbapenem-susceptible *K. pneumoniae* (carbapenems still work) |
| CRKP | 15 | Sepsis caused by carbapenem-resistant *K. pneumoniae* (carbapenems fail) |

| | Proteomics | Metabolomics |
|---|---|---|
| Acquisition | DIA mass spectrometry | LC-MS |
| Features | 1,458 protein groups | 1,073 metabolites |
| Also used | clinical lab values (CRP, procalcitonin, creatinine, …) | metabolite annotation (HMDB, ChEBI, KEGG, chemical class) |

The processed tables are downloaded by the notebook at run time.

## 📅 Syllabus

| Time | Session | Material |
|---|---|---|
| 0:00 – 1:00 | **Lecture: Knowledge graphs for omics**<br>Networks and graph theory · building networks from omics data · what a knowledge graph is and how KGs have been used · available biomedical KGs · sources (databases, ontologies, text, experimental data) · identifiers, ontologies, Biolink and KGX · property graphs vs RDF · querying and analysing graphs · graph machine learning | [Slides](slides/KG_omics_lecture.pptx) |
| 1:00 – 2:00 | **Hands-on: From omics tables to a queryable knowledge graph**<br>1. Load proteomics, metabolomics and clinical data · 2. Build a cross-omics correlation network · 3. Annotate it as a KG (KEGG pathways, chemical classes, STRING interactions, patient groups, lab values) · 4. Interrogate it: knowledge-supported correlations, hubs, modules, enrichment, paths, link prediction · 5. Export (KGX TSV, GraphML) · 6. *Optional:* load into Neo4j and query with Cypher | [Notebook](notebooks/KG_omics_practical.ipynb) · [Open in Colab](https://colab.research.google.com/github/Multiomics-Analytics-Group/course_knowledge_graphs_for_omics/blob/main/notebooks/KG_omics_practical.ipynb) |

## 💻 How to run the notebook

**Google Colab (recommended).** Click the *Open in Colab* badge above and choose **Runtime → Run all** once at the start: package installation and API calls (KEGG, STRING) then finish while the notebook is introduced. Exercises are marked ✏️ and their solutions are hidden in collapsible blocks.

**Locally.**

```bash
git clone https://github.com/Multiomics-Analytics-Group/course_knowledge_graphs_for_omics.git
cd course_knowledge_graphs_for_omics
pip install -r requirements.txt
jupyter lab notebooks/KG_omics_practical.ipynb
```

**Graph database (optional, part 6).** Either let the notebook install Neo4j Community inside Colab (no account needed), or create a free [Neo4j AuraDB](https://console.neo4j.io) instance and paste its connection details when asked.

If KEGG or STRING cannot be reached, the notebook falls back to the annotations shipped with the data and says so.

## 📁 What is in this repository

```
course_knowledge_graphs_for_omics/
├── README.md
├── LICENSE
├── requirements.txt
├── figures/        # logos
├── notebooks/
│   └── KG_omics_practical.ipynb   # hands-on (Google Colab)
└── slides/
    └── KG_omics_lecture.pptx      # lecture slides
```

## 📚 Further resources

### References

1. He J, *et al.* Serum proteomic profiling of sepsis patients reveals a protein-based diagnostic model, with metabolomic insights into carbapenem-resistant *Klebsiella pneumoniae* infection. *Front Immunol.* 2026. [doi:10.3389/fimmu.2026.1818068](https://doi.org/10.3389/fimmu.2026.1818068) *(course dataset)*
2. Barabási AL, Gulbahce N, Loscalzo J. [Network medicine: a network-based approach to human disease](https://doi.org/10.1038/nrg2918). *Nat Rev Genet.* 2011.
3. Santos A, *et al.* [A knowledge graph to interpret clinical proteomics data](https://pubmed.ncbi.nlm.nih.gov/35102292/). *Nat Biotechnol.* 2022. *(Clinical Knowledge Graph)*
4. Himmelstein DS, *et al.* [Systematic integration of biomedical knowledge prioritizes drugs for repurposing](https://elifesciences.org/articles/26726). *eLife.* 2017. *(Hetionet)*
5. Chandak P, Huang K, Zitnik M. [Building a knowledge graph to enable precision medicine](https://pubmed.ncbi.nlm.nih.gov/36732524/). *Sci Data.* 2023. *(PrimeKG)*
6. Morris JH, *et al.* [The scalable precision medicine open knowledge engine (SPOKE)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9940622/). *Bioinformatics.* 2023.
7. Wood EC, *et al.* [RTX-KG2: a system for building a semantically standardized knowledge graph for translational biomedicine](https://pmc.ncbi.nlm.nih.gov/articles/PMC9520835). *BMC Bioinformatics.* 2022.
8. Huang K, *et al.* [A foundation model for clinician-centered drug repurposing](https://zitniklab.hms.harvard.edu/projects/TxGNN/). *Nat Med.* 2024. *(TxGNN)*
9. Unni DR, *et al.* Biolink Model: a universal schema for knowledge graphs in clinical, biomedical, and translational science. *Clin Transl Sci.* 2022. [Biolink model](https://biolink.github.io/biolink-model/) · [KGX](https://github.com/biolink/kgx)
10. [KEGG REST API](https://www.kegg.jp/kegg/rest/keggapi.html) · [STRING API](https://string-db.org/help/api/) · [NetworkX](https://networkx.org) · [Neo4j Cypher manual](https://neo4j.com/docs/cypher-manual/current/)

### Tools developed by the Multi-omics Network Analytics group

- [Clinical Knowledge Graph (CKG)](https://github.com/MannLabs/CKG): platform to integrate and interpret clinical proteomics with a knowledge graph.
- [gdbcore](https://github.com/Multiomics-Analytics-Group/gdbcore): refactored core for building and querying omics knowledge graphs.

### Related courses

- [Multi-omics Data Analysis](https://github.com/Multiomics-Analytics-Group/course_multi-omics_analysis): the reference course for this module. Proteomics, metabolomics and multi-omics integration (SNF, MOFA, networks) with the same sepsis cohort.

## Acknowledgements

This module was developed by the [Multi-omics Network Analytics (MoNA) group](https://multiomics-analytics-group.github.io/) at DTU Health Tech for the course 27200 Data-driven Bioengineering, using the [Multi-omics Data Analysis](https://github.com/Multiomics-Analytics-Group/course_multi-omics_analysis) course as its reference. We thank He *et al.* for making both omics layers of their cohort publicly available.

## License

[Apache-2.0](LICENSE)
