# Twitter / X Thread — *TESK1* & *TESK2* Pseudosubstrate Plug Discovery

All tweets verified **<= 280 characters** (accounting for X/Twitter's 23-character link wrapping for `https://...` and raw text length).

---

### Tweet 1 *(Attach: `twitter/tesk_twitter_announcement.gif`)*
> I've been having my agents mine human AlphaFold structures for hidden molecular switches — and we found how two cofilin kinases (TESK1 & TESK2) turn themselves off! A conserved 19-aa C-terminal "plug" folds back into the catalytic cleft to physically block Cofilin.

---

### Tweet 2 *(Attach: `twitter/tweet_fig1_evolution_and_clash.png`)*
> 25 yrs ago, Toshima et al. showed chopping off TESK2's tail spikes activity ~10x, and 14-3-3β binds nearby. Without a structure, nobody saw why. Across 2,924 orthologs, this 19-aa plug emerged >550 Myr ago before 14-3-3β—and is missing from all 1,664 LIMK1/2 kinases.

---

### Tweet 3 *(text only, continues Beat 2)*
> Because AlphaFold alone isn't enough, we cross-checked with zero-MSA ESMFold and aligned against the LIMK1–Cofilin crystal structure. Independent models dock the plug at sub-angstrom register inside the pocket, burying ~850 Å² and clashing with 30 Cofilin residues.

---

### Tweet 4 *(Attach: `twitter/tweet_fig2_md_lock_and_split.png`)*
> Next we ran 4.5 µs of explicit-solvent AMBER MD (18 × 250 ns). WT TESK2 stays 93% locked, and a benign gnomAD control (A404V) stays 99.6% locked. Mutate 3 pocket anchors (NFR→AAA) and the plug pops open to 12% bound (p = 3.2e-4), exposing the Cofilin site.

---

### Tweet 5 *(text only, paralog twist)*
> Coolest twist (!!) came from comparing the two paralogs: TESK2 ends in a bulky Phe-Phe cap (GGKIKFFD, 1.04 Å RMSF) that self-locks tightly. TESK1 swaps in Leu-Leu (GGKIKLLD, 3.40 Å) and flops open alone—explaining why TESK1 leans harder on 14-3-3β clamping.

---

### Tweet 6 *(Attach: `twitter/tweet_fig3_genetics_cancer.png`)*
> Human genetics checks out too: in gnomAD v4, both 19-aa plugs are depleted of missense variants vs flanking linkers, with steep VEP pathogenicity spikes. And in TCGA tumors, truncations chop the tail right before the plug while leaving the kinase domain intact.

---

### Tweet 7 *(caveat + repo/preprint link)*
> Honest caveat: in isolated TESK1, TCGA hotspot R384W didn't pop the plug by itself in 250 ns MD (p = 0.11), so it may need 14-3-3β context. Full preprint, 4.5 µs MD data, and all code are live here (would love wet-lab tests of NFR→AAA!): https://github.com/koppikarp/tesk-autoinhibition-plug
