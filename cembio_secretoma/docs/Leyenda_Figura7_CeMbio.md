# Figure 7 legend (draft, English, paper style)

**Figure 7. Structural clustering of the Pfam domains of the CeMbio secretome.**
(A and B) Structural phylogenetic tree of 601 Pfam domains from the predicted secretome of the twelve CeMbio bacterial species, built with FoldTree (LDDT-based) from the AlphaFold models of their SwissProt homologs, and displayed without branch lengths. Clades with an LDDT diameter ≤ 0.6 were defined as structural clusters, and homogeneous neighbouring clusters were merged by manual curation, giving 96 clusters that group 400 domains (201 singletons). (A) Clusters of interest are highlighted by functional class (secretion and toxins; flagella, pili and fimbriae; adhesion and binding repeats; nucleases; other clusters containing candidate host-interacting proteins). Triangles mark domains from proteins flagged as candidate host-interacting effectors (red) or DNA-interacting (blue) by keyword annotation. (B) Clusters formed by hydrolases: carbohydrate-active enzymes, proteases and peptidases, lipases and esterases, cell-wall enzymes, nucleases, and other phosphatases/hydrolases. Cluster names correspond to the most frequent Pfam function among the members.
(C) AlphaFold model of the colicin-like DNase domain of P09882 (the SwissProt homolog of CP059139.1_1228, *Pseudomonas berkeleyensis*; 59% identity in the domain), colored by pLDDT, superimposed onto the DNase domain of colicin E9 (PDB 1BXI, chain B; pink). RMSD = 0.42 Å over 80 Cα pairs.
(D) AlphaFold model of the Endonuclease I domain of P25736 (homolog of JACAWY010000001.1_1127, *Pantoea nemavictus*), colored by pLDDT, superimposed onto *Vibrio vulnificus* endonuclease Vvn (PDB 1OUO, chain A; salmon). RMSD = 0.67 Å over 196 pruned Cα pairs (1.17 Å over all 203 pairs).
In (C) and (D), residues with pLDDT ≤ 55 were removed. Structure searches were made with Foldseek against PDB (E-value < 0.001). See also Table S-X (cluster list) and Table S-Y (Foldseek hits of the DNA-related domains).

# Notas para Maryam
- Los modelos de C y D son de homólogos SwissProt, no de las proteínas CeMbio. Falta (opcional) ColabFold de CP059139.1_1228 y JACAWY010000001.1_1127.
- La curación fue parcial (fusiones homogéneas). El paper hizo 84 clusters.
- Versión de Foldseek: la integrada en ChimeraX 1.12; base pdb100 consultada el 22/10/2026.
