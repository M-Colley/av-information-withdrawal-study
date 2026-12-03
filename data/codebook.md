# De-Identified Survey Dataset Codebook

## Files in `data/raw/`

The 11 semicolon-delimited LimeSurvey exports correspond to the 10 factorial cells (`2 modalities x 5 withdrawal schedules`) and the no-visualization baseline (`N = 137` deduplicated enrollees, `N = 84` five-session completers, `500` completed session records).

## De-Identification Protocol

1. **Participant pseudonyms (`PROLIFICID`):** Raw recruitment identifiers and self-generated subject codes were mapped deterministically to `P01` through `P84` for the 84 five-session completers (matching verbatim quote identifiers `[P02]` through `[P81]` in Section 5.10 of the manuscript) and `D01` through `D53` for partial-completion dropouts (`P07_typo` preserves the documented single-session typo merged into `P07` during data preparation).
2. **Timestamps and seeds:** Exact session timestamps (`submitdate`, `startdate`, `datestamp`) were replaced with `REDACTED`, and random survey seeds (`seed`) and panel return codes (`ReturnCode`) were cleared.

## Key Variables and Scale Scoring

- `VisModal`: Assigned modality (`A1_LED` = interior LED light bands, `A2_AR` = world-registered AR windshield display, `A3_Baseline` = no visualization overlays).
- `VisStrategie`: Assigned five-session schedule (`B1_keine Reduktion` = constant State 5, `B2` = gradual without recovery, `B3` = gradual with recovery, `B4` = fast without recovery, `B5` = fast with recovery).
- `DayThisTime`: Session index (`1` to `5`).
- `VideoKorrekt`: Per-session playback verification check (`Y` = video played correctly).
- `AC001[AC01]` to `AC005[AC01X]`: Embedded attention-check items (expected responses: `1, 3, 5, 1, 5`).
- `Trust[SQ001..SQ002]` and `Trust[SQ003..SQ006]`: Trust in Automation subscales (`1` = strongly disagree to `5` = strongly agree; `SQ004` and `SQ006` reverse-coded as `6 - x`).
- `TLX[TLXme]`: Raw NASA-TLX Mental Demand item (`1` = very low to `20` = very high).
- `SituAware[SART01..SART09]`: 9-item SART (`1` to `7` per item; `Demand = sum(01..03)`, `Supply = sum(04..07)`, `Understanding = sum(08..09)`, `SA = Understanding - (Demand - Supply)`).
- `vanDerAccept[*]`: German van der Laan acceptance differentials (`-2` to `+2`; `Usefulness` = 5 items, `Satisfaction` = 4 items).
- `perceivedSafety[SQ001..SQ004]`: Four 7-point semantic differentials (`-3` to `+3`).
- `SAM0[SQ001]`, `SAM1[SQ001]`, `SAM2[SQ001]`: 7-point Self-Assessment Manikin items for `Valence`, `Arousal`, and `Dominance` (`1` to `7`).
- `SUSGerman[SQ001..SQ006]`: 6-item German short SUS (`1` to `5`, scored `0` to `100`).
- `TUI[SQ001..SQ004]`: 4-item Technology Usage Inventory Immersion subscale (summed `4` to `28`).
- `VisItemsXY[*]`: Post-Session-5 element retention ratings (`-2` = definitely remove to `+2` = definitely keep).
- `rankVisualizationsY[1..6]` / `rankVisualizationsX[1..6]`: Post-Session-5 forced element rankings (`1` = most important to `6` = least important).
- `opinion`, `ImprovementVis`, `behaviorOpen`: Post-Session-5 open-ended German responses.
