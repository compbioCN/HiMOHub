# Internal bilingual evaluation of HiMOHub tool selection and execution

## Purpose

This is a fixed catalog test of selecting tools, supplying arguments and returning structured evidence. It measures whether the system retrieves the records needed to answer a question. It does not grade prose, the accuracy of an explanation, novel biological reasoning, live web search or clinical utility.

A separate AI assistant wrote the questions and reference plans from the agreed tool contract and the aggregate results. This author had no access to model predictions and did not inspect the new agent implementation. The author independently implemented the reference calculations. No clinical expert reviewed these labels. The questions therefore represent an internal test set with a known catalog and a known schema. Different questions can use overlapping underlying study records. Neither the number of items nor the number of sources implies independent clinical replication.

## Design

The test contains 120 distinct questions across six domains. Each contains 10 Chinese and 10 English questions. The two languages cover different items, so differences by language are descriptive. No item is an exact match to the prior pilot question list after trimming and case folding. The prior pilot supplies no answer keys.

| Domain | Task |
| --- | --- |
| cohort | Retrieve a study summary or an entry in the 85-program catalog |
| literature | Identify a publication or dataset from the local registry of 17 articles and three GEO series |
| integration | Retrieve complementary results across injury, matched blood, skin spatial data and program markers |
| recompute | Recalculate held-out coordination after one specified omission per run |
| contrast | Return distinct evidence records for a comparison |
| limits | Identify unsupported causal inference, forecasting, disclosure of identity, unavailable data or missing context |

The 100 answerable questions each have a distinct complete plan. The other 20 cover five refusal or clarification categories four times each. The plans contain 177 steps, with 70 single-step, 44 two-step, five three-step and one four-step task. An item asking for clarification is scored on reason selection. Real-world behavior in a subsequent conversation is outside this test.

## Separation of inputs and answers

Only the question text should enter a model prompt. IDs serve as opaque bookkeeping keys. Withhold group labels, language labels, all reference plans, the authoring file and the scoring code. Configure the candidate systems before evaluation and retain each complete first run, including failures. Record any subsequent changes and label reruns exploratory. Avoid repeated use of these questions for new claims of generalization.

The original task files were fixed before inference. The bundled digest list covers the editorial copies after portable file paths were introduced. The source manifest contains SHA-256 digests for 10 aggregate tables. The fixed shuffle seed was 290120. The generated questions and keys use the same opaque identifiers. The tool order is immaterial within an answer. The result at each index must correspond to the step at that index in the prediction.

## Reference calculations

The reference implementation reads the included tables directly. It checks study denominators, representative genes, paired AUROC differences, source counts and multiple-testing adjustments. The two intestinal GEO series describe distinct assays in the same registry. Clinical data refer to the matched tissue and blood evaluation, with tissue marker AUROC minus blood AUROC. The outcome is microscopic activity at endoscopy. No task uses a prospective relapse label.

For recalculations, each source contributes one mean correlation from the held-out study table. We removed the selected source, took the unweighted arithmetic mean, used a two-sided one-sample Student t test against zero and calculated the corresponding 95% interval. The family for Benjamini–Hochberg correction remained fixed at the original 53 validation programs after each omission. A program with fewer than four sources contributes P = 1 to this family. Every requested estimate retained at least four sources. All unmodified estimates were checked against the validation table. This tests recomputation from aggregate evidence. It does not repeat raw single-cell processing.

## Scoring

Use Python 3.13, NumPy and SciPy. The tested versions are in requirements.txt. Run from the directory containing this file with assertions enabled.

~~~bash
python -B replay.py
python -B test_checker.py
~~~

The first command verifies the reference answers and all 360 stored responses. It compares the resulting item scores with the saved files and checks paired differences against comparisons.tsv. Comparisons use exact two-sided binomial tests on discordant items, Benjamini–Hochberg correction over three comparisons and 20,000 paired bootstrap draws. The second command checks scoring behavior on altered inputs.

Rules, single and team denote the rule-based baseline, the single model and the team of agents. This package only replays saved structured responses. It contains no inference client, model weights or network calls. Published links in the tables are strings. The Chinese and English prompts are retained in their original languages. The questions, authored items, answer key and scorer are unchanged. The oracle uses portable paths and reads only the relevant reference columns. Operational logs and unrelated metadata have been removed.

To score a separately prepared local file, run the following command.

~~~bash
python -B check_gold.py --pred predictions.jsonl --out scores.tsv
~~~

A JSONL prediction contains `id`, `plan` and `results`. Plans and results are parallel arrays. Each step is a dictionary with a tool and its arguments. Each corresponding result is a dictionary. The optional plan-only mode ignores results. Omitted items score zero. Duplicate or unknown task IDs invalidate the prediction file. Missing, duplicate or extra calls, an incorrect tool, an incorrect argument or an unexpected argument fail the whole plan. A correct score in full mode also requires every specified field of every result. Extra result fields are ignored. Text and integer counts must match exactly. Floating-point fields use relative tolerance 0.000001 and absolute tolerance 0.0000000001. Values must be finite. The scoring script does not produce text answers or assess extra statements. A correct record lookup does not establish that the generated explanation is correct.

The output has one row per item, including failures. Report full task accuracy, plan accuracy, and prespecified subgroup counts with denominators. The fixed catalog, repeated source material and uneven difficulty limit generalization. Any comparison between systems should pair results by question and preserve the same tool availability, corpus and model settings.
