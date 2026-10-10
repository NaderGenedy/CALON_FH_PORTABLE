# FRCPath Part 2 (Chemical Pathology) -- Discord handover and 12-week tutor plan

Prepared: 2026-10-10. Owner: Dr Nader Genedy.
Status: **HANDOVER DRAFT -- Discord content NOT yet read.**

---

## 0. Read this first (honest status)

| Item | Status | Why |
|---|---|---|
| Discord channel content | **NOT ACCESSED** | The cloud session that wrote this file had no Discord connector, no Claude-in-Chrome tools and no computer-use link. No message has been read; nothing below is a summary of Discord content. |
| Exam regulations (RCPath) | **NOT VERIFIED** | rcpath.org was unreachable from the cloud container (DNS/network policy). Every format detail marked `[VERIFY]` must be checked against the current RCPath regulations before it is relied on. |
| Exam assumed | FRCPath Part 2, Chemical Pathology (medical route) | Inferred from the owner's RCPath Chemical Pathology training (ARCP 2026-29). Confirm. Note that a 2026 RCPath document refers to a "Clinical Biochemistry" Part 2 and states that changes have been made to that examination -- the next agent must establish which regulations apply to the owner's sitting. |
| Exam date | **UNKNOWN** | Plan is written as Week 1-12 relative to a start date; anchor it once the sitting date is known. |

Hard rule for the next agent: **never fill a gap in this file from memory.** If Discord or the regulations cannot be read, say so and stop that section.

---

## 1. How the next agent gets into Discord

Discord is reachable by one of three routes. Try them in this order.

### Route A -- Claude in Chrome (recommended; no bot needed)
1. Owner installs the **Claude in Chrome** extension and signs in with the same Claude account.
2. Owner opens the **Claude desktop app** and starts a **new** conversation (tools attach only at session start; a cloud session started earlier cannot see Chrome).
3. Owner is already logged in to Discord in that Chrome profile (discord.com/app).
4. Agent loads the `chrome-browser` skill, then the `mcp__claude-in-chrome__*` tools, opens a **new tab** at the channel URL and reads the page text.
5. Owner supplies: server name, channel name(s), and the channel link (`https://discord.com/channels/<server_id>/<channel_id>`).

### Route B -- Discord plugin with a bot (Claude Code CLI on the owner's machine)
```
/plugin install discord@claude-plugins-official
/reload-plugins
/discord:configure <bot-token>
```
- Requires a Discord **bot** created in the Discord Developer Portal, with *Message Content Intent* enabled, invited to the server with *Read Messages/View Channels* and *Read Message History*.
- A bot can only read servers it has been **invited to**. If the owner is not a server admin, a server admin must invite it -- otherwise use Route A.
- The token is a secret: enter it only in the owner's own terminal, never in chat, a file or a commit.

### Route C -- Claude.ai connector (cloud sessions)
- If a Discord connector is offered at https://claude.ai/customize/connectors, connect it, then start a **new** session.

### Whichever route works -- what to extract
For every channel in scope, capture into `docs_md/PART2_DISCORD_EXTRACT.md` (create it):
1. Channel inventory: name, purpose, pinned messages, date range covered.
2. Every exam-logistics fact (dates, venues, fees, format, changes) **with the message link and date** -- one row each.
3. Every shared resource (past-paper recall, question banks, slide decks, guidelines) -- title, link, who shared, date. Do not download copyrighted material wholesale; record the pointer.
4. Recurring "high-yield" topics -- count how many distinct messages raise each topic (this becomes the priority weighting in Section 3).
5. Conflicting claims -- list both versions and the more authoritative source.
6. Anything personal (names, phone numbers, candidate numbers) -- **do not copy**; refer to it generically.

Then reconcile each logistics claim against the RCPath regulations and mark it PASS / CONFLICT / UNVERIFIED.

---

## 2. Exam structure -- to be filled from verified sources only

| Component | Format | Duration | Pass rule | Source |
|---|---|---|---|---|
| Written | `[VERIFY]` | `[VERIFY]` | `[VERIFY]` | RCPath regulations, current year |
| Practical / data-interpretation | `[VERIFY]` | `[VERIFY]` | `[VERIFY]` | RCPath regulations, current year |
| Oral / viva | `[VERIFY]` | `[VERIFY]` | `[VERIFY]` | RCPath regulations, current year |
| Eligibility and timing | `[VERIFY]` | -- | -- | RCPath regulations; curriculum |

Starting points the next agent should open (search results returned these; contents not read):
- RCPath Clinical Biochemistry examination regulations 2026 -- https://www.rcpath.org/asset/2831AB81-1F98-4165-980BC535DE856C0F (identity of this asset unconfirmed)
- RCPath Transitional Curriculum for Specialty Training in Chemical Pathology (August 2021) -- located via rcpath.org search; confirm the asset link.
- RCPath examinations news page (for recent changes to Part 2).

---

## 3. Examiner-tutor plan: 8 weeks curriculum + 4 weeks review

### Tutoring method (every week)
- **Monday -- brief.** Tutor sets the week's topics and 3 learning targets per topic.
- **Tue-Thu -- learn.** Primary source first (current UK/European guideline, then a standard textbook chapter, e.g. Tietz), then 10-15 data-interpretation cases per topic.
- **Friday -- examine.** Tutor runs a 60-minute mock under exam conditions in the verified format (Section 2), marks it against a written scheme, and gives three named weaknesses.
- **Weekend -- repair.** Re-do every missed case; one-page "examiner's crib" per topic (key cut-offs with their source, pitfalls, interferences, next test to order).
- **Weekly log.** Append to `docs_md/PART2_PROGRESS_LOG.md`: hours, cases done, mock score, weaknesses carried forward. A weakness carried for 2 weeks running is promoted to the following Monday's brief.

### Working topic map
This is a planning map of core Chemical Pathology domains; it is **not** the official syllabus. Reconcile it line-by-line with the RCPath curriculum, and re-weight it using the Discord high-yield counts (Section 1).

| Week | Block | Topics | Friday mock focus |
|---|---|---|---|
| 1 | Analytical foundations | Method principles (photometry, immunoassay, MS, electrophoresis); analytical interferences (haemolysis, icterus, lipaemia, heterophile antibodies, macro-analytes, biotin); pre-analytical error; reference intervals; reference change value | Interpreting implausible results |
| 2 | Quality and governance | IQC/EQA, Westgard rules, measurement uncertainty, method verification and validation, UKAS/ISO 15189, POCT, laboratory management, audit, incident handling | Lab-management / QA short answers |
| 3 | Renal, water and electrolytes | Sodium, potassium, osmolality, acid-base, AKI/CKD, eGFR equations, proteinuria, stones, tubular disorders | Electrolyte and acid-base cases |
| 4 | Liver, GI and nutrition | LFT patterns, bilirubin disorders, porphyrias, malabsorption, faecal tests, nutrition and refeeding, trace elements, vitamins | Jaundice and nutrition cases |
| 5 | Endocrinology I | Pituitary, adrenal (Cushing's, adrenal insufficiency, CAH, phaeochromocytoma), dynamic function tests | Dynamic-test interpretation |
| 6 | Endocrinology II and bone | Thyroid (incl. assay interference), reproductive, calcium, phosphate, magnesium, PTH, vitamin D, metabolic bone disease | Calcium and thyroid cases |
| 7 | Lipids, diabetes and cardiovascular | Lipid disorders incl. FH diagnosis and genetic testing, Lp(a), secondary dyslipidaemia, lipid-lowering therapy; diabetes diagnosis, HbA1c limitations, hypoglycaemia work-up; cardiac markers | Lipid clinic and hypoglycaemia cases |
| 8 | Paediatrics, IEM, toxicology, tumour markers | Newborn screening, inherited metabolic disease presentations, TDM, poisoning and overdose, drugs of abuse, tumour markers and their misuse, pregnancy | Mixed paediatric and toxicology cases |
| 9 | Review I | Full mock (whole verified format); re-teach the 5 weakest topics from the log | Full mock 1 |
| 10 | Review II | Viva practice: 3 x 30-min mock vivas (management, ethics, clinical scenarios); case marathons | Full mock 2 |
| 11 | Review III | Weak-topic sprint; recent guideline changes; Discord high-yield list worked through end to end | Full mock 3 |
| 12 | Taper | Short daily case sets, crib sheets only, logistics check (venue, ID, timetable); no new material after day 3 | Light mixed set |

### Progress gates (tutor decides, student does not self-certify)
- **End of Week 4:** at least 60% of weekly mock marks achieved across Weeks 1-4 *(internal tutor threshold, not the RCPath pass mark)*; otherwise compress Week 8 and use Week 9 as overflow.
- **End of Week 8:** every topic has a crib sheet and at least 30 cases done.
- **End of Week 10:** two full mocks marked; the pass/fail decision on readiness is made against the **verified** RCPath pass rule, not a guessed one.

### Tutor's examining stance
- Ask "what would you do next, and why?" after every interpretation -- the examiner tests decisions, not recall.
- Demand the source for every cut-off the student quotes; an unsourced number is marked wrong.
- Penalise over-investigation and missed interferences as heavily as missed diagnoses.
- Close each viva with one laboratory-management or patient-safety question.

---

## 4. Checklist for the next agent

1. Confirm with the owner: exam (Chemical Pathology vs Clinical Biochemistry route), sitting date, Discord server/channel links.
2. Access Discord via Route A, B or C (Section 1); write `PART2_DISCORD_EXTRACT.md` with message links.
3. Read the current RCPath regulations and curriculum; fill Section 2; replace every `[VERIFY]`.
4. Re-weight Section 3 using verified syllabus plus Discord high-yield counts; anchor Week 1 to a real date.
5. Create `PART2_PROGRESS_LOG.md` and run the weekly cycle.
6. Do not commit Discord member names, personal data, bot tokens or copyrighted book content to this repository.
