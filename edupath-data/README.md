# EduPath: data and validation scripts

Supplementary material for the paper "EduPath ..." (IEEE DG 2027).

## Data (aggregated, no personal data)
- data/transitions_2025_2026.csv - 1118 matched rows: gop, univ, quota, year, passing score, grants (2025: aggregator; 2026: official list of grant holders, aggregated per programme group x university x quota).
- data/ntc2026_agg.csv - aggregates from the official 2026 grant-holder list.
- data/min_scores_2026_by_gop_uid.json - official minimum UNT scores 2026 (NTC spreadsheet).
- data/map_accepted.json - mapping of university codes to ids.

## Scripts
- backtest.py - main backtest (5-fold CV by programme group): python3 backtest.py data/transitions_2025_2026.csv --cv-by-gop 5
- extra_checks.py - paired bootstrap, |k|<=10, max(pi_t, m_t+1) rule, safe/medium/reach table
- cv_max.py - cross-validated Brier for pi_t and max-rule bases (needs extra_checks.py paths adjusted)
- pipeline/ - PDF parsing and university matching (paths are working paths)

## Sources
Official order No. 443 and No. 210; press release of the Ministry of Science and Higher Education (7 Aug 2026); testcenter.kz minimum scores 2026.
Check the terms of the original sources before redistributing the 2025 aggregator values.

## Note on Table I of the paper (catalogue size)
data/ntc2026_agg.csv holds all rows of the official list. Table I of the paper counts only the catalogue rows: general quota, full-time, funder mnvo (1266 rows, 43 420 grants, 88 university codes), minus (a) 9 rows (649 grants) of two programme groups, B083 and B161, that are not among the 131 GOPs of the catalogue, and (b) 1 row without a university code (B058, passing score 50, 969 grants). The result is 1256 rows, 87 universities and 41 802 grants, as in Table I. The filter does not affect the validation results (they use only the 1118 matched rows of data/transitions_2025_2026.csv).
