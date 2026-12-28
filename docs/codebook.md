# Network codebook

The directed network represents hazard interactions recorded in the 2025 UNDRR–ISC Hazard Information Profiles. It contains 244 nodes (236 individual hazards and eight domain aggregates) and 1,857 unique directed edges.

## Node fields

`data/raw/nodes_0920.xlsx` contains one row per node. `data/processed/nodes.csv` exports the same field names below.

| Field | Meaning |
|---|---|
| `id` | Unique node ID. Used by the edge table. |
| `domain` | Domain code from the table below. |
| `type` | Node type. `Several Hazards` marks the eight aggregate nodes excluded in the sensitivity analysis. |
| `label_en` | English hazard label. Defaults to the ID when the column is absent. |

| Code | Domain |
|---|---|
| BI | Biological |
| CH | Chemical |
| EN | Environmental |
| ET | Extraterrestrial |
| GH | Geohazards |
| MH | Meteorological and Hydrological |
| SO | Societal |
| TL | Technological |

## Edge fields

`data/raw/edges_0920.xlsx` contains 1,926 records. The script normalises the endpoint columns to `src` and `dst`, collapses duplicates by ordered pair, and uses a simple, binary graph for analysis.

| Field | Meaning |
|---|---|
| `src`, `dst` | Source and destination node IDs. Input columns may be named `from` and `to`, or `source` and `target`. |
| `weight` | Defaults to 1 in the input. The analysis assigns every unique edge a weight of 1. |
| `edge_count` | Number of input records for each directed edge. |
| `polarity` | Sign of the weighted sum of input polarity values. Missing input values default to 0. |
| `evidence` | Optional provenance text. Text from duplicate records is combined. |

The processed edge CSV includes `src`, `dst`, `weight` and `edge_count`. Polarity and evidence remain available in the analysis workbook.

## Main summaries

In-degree and out-degree count incoming and outgoing edges. Amplifier counts record non-MH nodes appearing between the endpoints of directed shortest paths from MH nodes.

The census counts all 16 directed triad classes. The primary connected-class comparisons use 13 classes, excluding `003`, `012` and `102`. An induced 021C is a directed two-edge chain among three nodes with no other edges among them. Its joint domain code records source, relay and sink in that order. O/E is the observed count divided by the null mean.
