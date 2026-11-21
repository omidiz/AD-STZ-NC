# 1. Introduction — draft 1 (2026-11-21)

Status: first draft, to be revised after the results. Numbers in brackets refer to `paper/references.md`.
Every reference was written from memory and must be checked in PubMed before use (status column in `references.md`).
Sentences marked `[CHECK]` make a claim about the literature that needs a short search before submission.

---

**¶1 — The broad problem: smoking and dementia.**
Alzheimer's disease (AD) is the most common cause of dementia, and a large part of dementia risk is attributed to modifiable
factors. Smoking is one of them: the 2024 Lancet Commission on dementia lists it among the fourteen modifiable risk factors [1],
and studies that account for tobacco-industry affiliation of the authors associate smoking with a higher risk of AD [2].
Several mechanisms have been proposed, including oxidative stress, inflammation and vascular damage [3].

**¶2 — The complication: nicotine is not tobacco smoke ("nicotine paradox").**
Tobacco smoke contains thousands of compounds, and nicotine, its addictive component, acts on nicotinic acetylcholine receptors
that support attention, learning and synaptic plasticity [4, 5]. Cholinergic signalling is impaired in AD [6], nicotine improves
some cognitive measures in animals [7], and transdermal nicotine has been tested in a pilot trial in mild cognitive impairment [8].
In AD mouse models, chronic nicotine has been reported to reduce amyloid pathology [9] but also to worsen tau pathology [10],
whereas cigarette smoke worsened amyloid pathology [11]. The relationship between nicotine and AD may therefore run in both
directions, and human data alone cannot separate the effect of nicotine from that of smoke.

**¶3 — Why the hippocampus and the prefrontal cortex, and why transcriptomics.**
The hippocampus is affected early in AD and underlies the memory effects of nicotine [7]; the prefrontal cortex is central to
addiction and executive control [12] and is also affected in AD. Genome-wide expression profiling of these regions can show which
genes and pathways the two conditions change, and whether they change them in the same or in opposite directions. Many such
datasets are public, for nicotine and smoke exposure as well as for AD mouse models.

**¶4 — The gap.**
These datasets were produced in different laboratories and analysed with different reference genomes, quantification tools and
statistical methods, which makes their published gene lists hard to compare. Most nicotine studies are small (often 3–6 animals
per group), and with so few replicates single-study results are unstable [13]. Transcriptomic changes in AD mouse models are
better characterised [14], but to our knowledge they have not been compared with the effects of chronic nicotine in the same brain
regions using one uniform analysis `[CHECK]`. Public data can be re-processed at scale from raw reads [15], which allows such a
comparison without new animal experiments.

**¶5 — What we did (aim).**
Here we systematically searched public repositories for mouse RNA-seq data on chronic nicotine or cigarette-smoke exposure and on
AD models in the hippocampus and prefrontal cortex. We re-processed all raw reads with one pipeline (one reference genome and
annotation, two quantification methods and two differential-expression methods), analysed each tissue separately, and asked
(i) how robust the effects of chronic nicotine are in each study and across studies, and (ii) whether the genes and pathways changed
by nicotine overlap with those changed in AD models, and in which direction. `[later: one sentence on the main finding]`
