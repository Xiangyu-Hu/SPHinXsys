# OPHELIE client reports pack (Linux preview 0.2.0)

This folder holds client-facing delivery docs. Sources: current Linux desktop tree / preview pack, retained CLI/GUI run evidence, and acceptance matrix A01–A15.  
**UI screenshots**: no live window at writing time; layouts are described structurally. Drop local captures into `figures/` using the names below.

| Document | Purpose | Status |
|---|---|---|
| [01_software_user_guide.md](./01_software_user_guide.md) | Install, UI regions, two-case workflow, common pitfalls | Draft ready |
| [02_software_acceptance_test_report.md](./02_software_acceptance_test_report.md) | A01–A15 plus CLI/short-run evidence (PASS / not tested as recorded) | Draft ready |
| [03_scope_and_known_limits.md](./03_scope_and_known_limits.md) | Commitment boundary; avoid over-claiming | Draft ready |
| [04_delivery_checklist_and_version.md](./04_delivery_checklist_and_version.md) | Preview pack contents, hashes, environment | Draft ready |
| [99_briefing_for_external_writers.md](./99_briefing_for_external_writers.md) | Single feed for external rewrite/layout help | Optional |
| [OPHELIE_client_case_ops_and_acceptance.pdf](./OPHELIE_client_case_ops_and_acceptance.pdf) | Client case ops & acceptance PDF | As delivered |

Internal technical notes (do not ship as client body text):

- `../OPHELIE_LINUX_TO_WINDOWS_PARITY_HANDOFF_2026-11-24.md`
- `../OPHELIE_PHYSICS_SOLVER_CASE_CHANGELOG_2026-11-24.md`
- `../230_OPHELIE_LINUX_DESKTOP_THIRD_PARTY_REVIEW_CURSOR_PLAN_2026-11-21.md` §9

**Suggested screenshots (≈5 minutes)**

1. Main window after launch (prep + basic params)  
2. Cooling-boundary dropdown expanded  
3. “Prep settings summary” dialog  
4. Run-page monitor (timestep / log)  
5. Post-process with one VTP frame open  

Place under `client_reports/figures/` as `fig01_main.png` … `fig05_post.png`.
