# Final submission: Submission 6, cleaned

Start: Submission 6 ranked list (`results/submissions/submission_6_full_order.csv`: Dae's 40-target block + S5 no-Geneformer RWR, restart 0.3, as in `scripts/build_clinical_prior_rwr.py`). Script: `scripts/clean_submission.py`.

## Removed from the original top 100 (11)

| Gene | Original rank | Reason |
|---|---|---|
| CD3E | 13 | failed in IBD trials by consensus: Visilizumab phase 2/3 UC terminated for no efficacy with more adverse events; authors: T-cell depletion strategies may not work in UC. Foral |
| GUCY2C | 20 | IBD drug only treats symptoms, not disease: Plecanatide/dolcanatide are constipation/IBS drugs; no IBD disease-modifying trial found. |
| IL2RA | 27 | failed in IBD trials by consensus: Daclizumab (Gut 2006) and basiliximab (Gastroenterology 2012) RCTs both failed in UC. |
| IL2RG | 31 | failed in IBD trials by consensus: Daclizumab (Gut 2006) and basiliximab (Gastroenterology 2012) RCTs both failed in UC. |
| IL2RB | 33 | failed in IBD trials by consensus: Daclizumab (Gut 2006) and basiliximab (Gastroenterology 2012) RCTs both failed in UC. |
| CD274 | 60 | PD-L1: blocking it (cancer immunotherapy) causes colitis |
| IL1RN | 64 | is itself the IL-1 blocking drug (anakinra); IL1R1 and IL1B are the targets |
| SHC1 | 77 | SHC adaptor shared by many receptor pathways |
| CD80 | 78 | failed in IBD trials by consensus: Abatacept: four placebo-controlled trials (CD and UC induction and maintenance), not efficacious (Sandborn 2012). |
| PDCD1LG2 | 80 | PD-L2: second PD-1 ligand; blocking the PD-1 pathway causes colitis |
| ICAM1 | 81 | failed in IBD trials by consensus: Alicaforsen IV not better than placebo in CD phase 2 and phase 3 trials (pouchitis enema is a separate, local use). |

Also removed wherever they rank (none in the top 100 unless listed above): CCR9, CD3D, CD3G, CD86, CNR2, IFNAR1, IFNAR2, IL13, MMP9

## Proven targets added at the bottom (3): known-target prior, reported

| Gene | Evidence rank | Final rank |
|---|---|---|
| PPARG | 532 | 98 |
| IL12A | not in U (too rarely detected) | 99 |
| IL12B | not in U (too rarely detected) | 100 |

Genes they displaced (the lowest-ranked of the cleaned top 100): ITGA3, PRKCB, EREG

Proven targets already in the original top 100: IL23A (10), ITGA4 (3), ITGB1 (5), ITGB7 (8), JAK1 (4), JAK2 (1), JAK3 (2), TYK2 (6), S1PR1 (12), S1PR4 (9), S1PR5 (11), TNF (7)

## Final list

1. JAK2, 2. JAK3, 3. ITGA4, 4. JAK1, 5. ITGB1, 6. TYK2, 7. TNF, 8. ITGB7, 9. S1PR4, 10. IL23A, 11. S1PR5, 12. S1PR1, 13. TNFSF15, 14. PDE4B, 15. PDE4A, 16. PDE4D, 17. MADCAM1, 18. SMAD7, 19. ELANE, 20. NCBP1, 21. NCBP2, 22. CXCR2, 23. CXCL10, 24. CXCR1, 25. CCL11, 26. IL1B, 27. IL1RAP, 28. IL1A, 29. CD40LG, 30. TNFRSF4, 31. IL4R, 32. PTGER4, 33. MAP3K8, 34. RIPK1, 35. ITGA2, 36. NFKB1, 37. IL1R1, 38. ITGAL, 39. CCL2, 40. CCR5, 41. IL1R2, 42. IL18R1, 43. TNFRSF1A, 44. CCRL2, 45. ITGAV, 46. STAT3, 47. SYK, 48. ITGB2, 49. IL18RAP, 50. ALOX5, 51. CCL19, 52. IL6ST, 53. CCR3, 54. ALOX5AP, 55. ITGA5, 56. ITGB8, 57. CCR1, 58. CCL20, 59. WNT5A, 60. CCL8, 61. EGFR, 62. TNFSF8, 63. CXCL2, 64. CXCL9, 65. IL7R, 66. CXCL11, 67. TRAF2, 68. PTPN6, 69. IL27, 70. TNFRSF8, 71. IGF1R, 72. BIRC3, 73. CD55, 74. S100A9, 75. IFNGR1, 76. ROR1, 77. SEMA3C, 78. SOCS1, 79. AREG, 80. LSP1, 81. CCR7, 82. S100A8, 83. FPR2, 84. CD28, 85. PPIF, 86. ITGAM, 87. TNFAIP3, 88. ITGAX, 89. ADGRE5, 90. FAS, 91. CXCR4, 92. PTPRC, 93. LITAF, 94. SOCS3, 95. FPR1, 96. NR4A3, 97. ROR2, 98. PPARG, 99. IL12A, 100. IL12B

Reproduce: `../.venv/bin/python scripts/clean_submission.py 6 results/submissions/submission_6_full_order.csv`, then copy `submission_6_clean.csv` to `final_submission.csv`.
