# Twitter / X Thread — *TESK1* & *TESK2* Pseudosubstrate Plug Discovery

All tweets verified **<= 280 characters** (accounting for X/Twitter's 23-character link wrapping for `https://...`).

---

### Tweet 1 *(Attach: `twitter/tesk_twitter_announcement.gif`)*
> I've been having my agents mine human AlphaFold structures for hidden molecular switches — and we found how two actin-remodeling kinases (TESK1 & TESK2) turn themselves off! A conserved 19-aa C-terminal "plug" folds back into the pocket to physically block Cofilin.

---

### Tweet 2 *(Attach: `twitter/tweet_fig1_evolution_and_clash.png`)*
> 25 yrs ago, Toshima et al. showed cutting TESK2's tail spikes activity ~10x, and an inhibitory clamp protein (14-3-3β) binds nearby. Without a structure, nobody knew why. Across 2,924 orthologs, this plug evolved >550 Myr ago before 14-3-3β—absent in sister LIMK1/2.

---

### Tweet 3 *(text only)*
> Because AlphaFold isn't enough alone, we cross-checked with an independent folding model (ESMFold) and aligned to the sister kinase–Cofilin crystal structure. Both dock the plug at sub-angstrom match inside the pocket, burying ~850 Å² and clashing with 30 Cofilin residues.

---

### Tweet 4 *(Attach: `twitter/tweet_fig2_md_lock_and_split.png`)*
> Next we ran 4.5 µs of explicit-water molecular dynamics (18 × 250 ns). Wild-type TESK2 stays 93% locked, and a harmless human variant (A404V) stays 99.6% locked. Mutate 3 pocket anchors (NFR→AAA) and the plug pops open to 12% bound (p = 3.2e-4), exposing the Cofilin site.

---

### Tweet 5 *(text only)*
> Coolest twist (!!) came from comparing the two human paralogs: TESK2 ends in a bulky Phe-Phe cap (GGKIKFFD) that locks tight on its own. TESK1 swaps in Leu-Leu (GGKIKLLD) and flops open alone—explaining why TESK1 leans harder on that 14-3-3β inhibitory clamp.

---

### Tweet 6 *(Attach: `twitter/tweet_fig3_genetics_cancer.png`)*
> Human genetics checks out too: across human genomes (gnomAD), mutations inside both 19-aa plugs are strongly purged vs flanking regions. And in patient tumor genomes, truncating mutations cleanly chop off the tail right before the plug while leaving the kinase intact.

---

### Tweet 7 *(repo/preprint link)*
> Honest caveat: in isolated TESK1, one recurrent tumor mutation in the plug (R384W) didn't pop it open on its own in 250 ns simulations (p = 0.11), so it may need full-length 14-3-3β context. Preprint, 4.5 µs MD data & code are live: https://github.com/koppikarp/tesk-autoinhibition-plug
