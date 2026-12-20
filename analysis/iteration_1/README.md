# Local execution results

```sh
yaz008@besserwisser:~/Desktop/Archive/R/project$ Rscript analysis/iteration_1/Henriksen_analysis.R
       
        mock IAV
  lean     4   8
  obese    4   9
18459 генов, 25 образцов. Дробных значений: 37284 из 461475 
calcNormFactors has been renamed to normLibSizes
Генов после фильтрации: 15835 
        total detected   top_ten       tmm
[1,] 30833453    16925 0.1070356 0.8813071
[2,] 34074097    17132 0.2356182 1.0890321
[1] 22.32 14.63  9.16  5.44  5.02
   animal      group      pc_one     pc_two
1     104   lean_IAV -31.5669536  -5.850145
2     108  obese_IAV  19.1157778  55.254457
3     111  obese_IAV -30.2374021  -8.962230
4     113 obese_mock -28.8632653 -15.506264
5     124   lean_IAV  -7.5384095  -7.445951
6     125  obese_IAV  18.7252524  13.340161
7     127  lean_mock -36.9483676   8.837017
8     130 obese_mock -37.5812367 -16.308703
9     135  obese_IAV -10.2302185   4.719693
10    148   lean_IAV  31.4061777  41.960569
11    149  obese_IAV -40.1373583  -6.615370
12    156   lean_IAV  43.6738075  15.215492
13    157 obese_mock  -0.6444007 -19.961771
14    432  lean_mock -32.2663281 -30.971192
15    435 obese_mock  68.5343731 -63.368379
16    448  obese_IAV  31.5919844  25.592130
17    454   lean_IAV  42.9284811   3.993232
18    457   lean_IAV  26.1858215 -12.340533
19    460  obese_IAV  13.2346829  -3.717456
20    461   lean_IAV -31.9126635  25.171425
21    465   lean_IAV   6.1896478   4.172939
22    466  obese_IAV -18.7691554  18.769943
23    474  lean_mock  16.6094203 -10.180905
24    486  obese_IAV -21.6401168  17.909140
25    487  lean_mock  10.1404495 -33.707300
analysis/iteration_1/figures_slides/01_qc.png
analysis/iteration_1/figures_slides/02_pca.png
voomLmFit is now recommended over voom
# A tibble: 4 × 7
  comparison  tested significant    up  down total    min_fdr
  <chr>        <int>       <int> <int> <int> <int>      <dbl>
1 baseline     15835           3     2     1     3 0.000160  
2 interaction  15835           2     1     1     2 0.0464    
3 lean         15835          30    12     7    19 0.00000139
4 obese        15835          18     2    10    12 0.00534   
       
        FALSE  TRUE
  FALSE 15804    12
  TRUE     19     0
# A tibble: 6 × 10
  id        symbol       comparison  effect    low     high statistic p_value    fdr hit  
  <chr>     <chr>        <chr>        <dbl>  <dbl>    <dbl>     <dbl>   <dbl>  <dbl> <lgl>
1 100037286 ARNTL        interaction  1.54   0.990  2.09         5.78 5.86e-6 0.0464 TRUE 
2 110259967 LOC110259967 interaction -4.43  -5.97  -2.88        -5.90 4.38e-6 0.0464 TRUE 
3 100626432 SNRPN        interaction -0.468 -0.673 -0.262       -4.69 9.03e-5 0.476  FALSE
4 110260059 CYS1         interaction -1.12  -1.64  -0.609       -4.50 1.47e-4 0.584  FALSE
5 100037992 PSMB7        interaction -0.330 -0.652 -0.00811     -2.12 4.49e-2 0.603  FALSE
6 100037993 RPL10A       interaction -0.396 -0.675 -0.118       -2.94 7.15e-3 0.603  FALSE
calcNormFactors has been renamed to normLibSizes
voomLmFit is now recommended over voom
converting counts to integer mode
[1] "Intercept"                  "physique_obese_vs_lean"     "infection_IAV_vs_mock"     
[4] "physiqueobese.infectionIAV"
# A tibble: 3 × 7
  comparison   voom rounded_voom changed deseq shared deseq_bh
  <chr>       <int>        <int>   <int> <int>  <int>    <int>
1 interaction     2            2       0     6      2        8
2 lean           19           19       0    94     19      200
3 obese          12           12       0   367     12      532
# A tibble: 2 × 7
  symbol       effect    low  high    fdr deseq_fc deseq_fdr
  <chr>         <dbl>  <dbl> <dbl>  <dbl>    <dbl>     <dbl>
1 ARNTL          1.54  0.990  2.09 0.0464     1.44 0.00559  
2 LOC110259967  -4.43 -5.97  -2.88 0.0464    -4.71 0.0000387
[1] 0.2226884
analysis/iteration_1/figures_slides/03_effects.png
analysis/iteration_1/figures_slides/04_genes.png
# A tibble: 2 × 3
  symbol       effect    fdr
  <chr>         <dbl>  <dbl>
1 ARNTL          1.54 0.0464
2 LOC110259967  -4.43 0.0464
        100037286 110259967
Min.       317.00    2.4400
1st Qu.    792.00    4.8800
Median    1240.00    8.4800
Mean      1119.92   18.4148
3rd Qu.   1452.00   25.5500
Max.      1624.00   59.6000
Фон: 6089 генов. Категорий: 3010 
# A tibble: 4 × 4
# Groups:   method [2]
  method comparison annotated discoveries
  <chr>  <chr>          <int>       <int>
1 deseq  lean              37           0
2 deseq  obese            152          13
3 voom   lean               7           0
4 voom   obese              7           0
# A tibble: 4 × 9
  method comparison go_id       size     n annotated expected            p       fdr
  <chr>  <chr>      <chr>      <int> <int>     <int>    <dbl>        <dbl>     <dbl>
1 deseq  obese      GO:0051607    80    13       152   2.00   0.0000000652 0.0000491
2 deseq  lean       GO:0051607    80     0        37   0.486  1            1        
3 voom   lean       GO:0051607    80     0         7   0.0920 1            1        
4 voom   obese      GO:0051607    80     0         7   0.0920 1            1        
# A tibble: 10 × 4
   go_id      term                                                               n     fdr
   <chr>      <chr>                                                          <int>   <dbl>
 1 GO:0009607 response to biotic stimulus                                       31 3.02e-5
 2 GO:0043207 response to external biotic stimulus                              30 3.02e-5
 3 GO:0051707 response to other organism                                        30 3.02e-5
 4 GO:0051607 defense response to virus                                         13 4.91e-5
 5 GO:0140546 defense response to symbiont                                      24 8.35e-5
 6 GO:0044419 biological process involved in interspecies interaction betwe…    30 8.62e-5
 7 GO:0045087 innate immune response                                            23 8.62e-5
 8 GO:0098542 defense response to other organism                                25 1.75e-4
 9 GO:0009615 response to virus                                                 13 1.75e-4
10 GO:0006952 defense response                                                  30 1.04e-3
analysis/iteration_1/figures_slides/05_go.png
# A tibble: 4 × 5
# Groups:   physique [2]
  physique infection     n   mean     sd
  <fct>    <fct>     <int>  <dbl>  <dbl>
1 lean     mock          4 -0.253 0.362 
2 lean     IAV           8  0.127 0.307 
3 obese    mock          4 -0.377 0.0818
4 obese    IAV           9  0.167 0.412 
  estimate      2.5 %     97.5 %          p 
 0.1634399 -0.4430705  0.7699503  0.5811328 
analysis/iteration_1/figures_slides/06_score.png
# A tibble: 2 × 2
  sample_title    delta
  <chr>           <dbl>
1 lean-mock_127 0.00395
2 lean-mock_487 0.273  
      NGenes Correlation Direction    PValue
virus     80   0.1317561        Up 0.6780822
15549 генов с координатами, 492 окон
# A tibble: 4 × 5
# Groups:   method [2]
  method comparison mapped min_fdr  hits
  <chr>  <chr>       <int>   <dbl> <int>
1 deseq  lean           93  1          0
2 deseq  obese         360  0.311      0
3 voom   lean           19  0.0945     0
4 voom   obese          12  0.335      0
analysis/iteration_1/figures_slides/07_genome.png
analysis/iteration_1/figures_slides/08_heatmap.png
analysis/iteration_1/figures_slides/09_overlap.png
 
Warning: The system is configured to read the RTC time in the local time zone.
         This mode cannot be fully supported. It will create various problems
         with time zone changes and daylight saving time adjustments. The RTC
         time is never updated, it relies on external facilities to maintain it.
         If at all possible, use RTC in UTC by calling
         'timedatectl set-local-rtc 0'.
R version 4.6.1 (2026-06-24)
Platform: x86_64-redhat-linux-gnu
Running under: Fedora Linux 44 (KDE Plasma Desktop Edition)

Matrix products: default
BLAS/LAPACK: FlexiBLAS OPENBLAS-OPENMP;  LAPACK version 3.12.1

locale:
 [1] LC_CTYPE=en_US.UTF-8    LC_NUMERIC=C            LC_TIME=en_US.UTF-8    
 [4] LC_COLLATE=en_US.UTF-8  LC_MONETARY=en_US.UTF-8 LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8    LC_NAME=C               LC_ADDRESS=C           
[10] LC_TELEPHONE=C          LC_MEASUREMENT=C        LC_IDENTIFICATION=C    

time zone: Europe/Moscow
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] edgeR_5.0.1   limma_4.0.1   ggplot2_4.0.5 readr_2.2.0   stringr_1.6.0 purrr_1.3.0  
[7] tidyr_1.3.2   dplyr_1.2.1  

loaded via a namespace (and not attached):
 [1] SummarizedExperiment_1.44.0 gtable_0.3.6                ggrepel_0.9.8              
 [4] lattice_0.22-9              Biobase_2.74.1              tzdb_0.5.0                 
 [7] vctrs_0.7.4                 tools_4.6.1                 generics_0.1.4             
[10] stats4_4.6.1                parallel_4.6.1              tibble_3.3.1               
[13] pkgconfig_2.0.3             Matrix_1.7-5                RColorBrewer_1.1-3         
[16] S7_1.0.1                    S4Vectors_0.52.1            readxl_1.6.0               
[19] lifecycle_1.0.5             compiler_4.6.1              farver_2.1.2               
[22] textshaping_1.1.0           statmod_1.5.3               DESeq2_1.54.2              
[25] Seqinfo_1.4.0               codetools_0.2-20            pillar_1.11.1              
[28] crayon_1.5.3                BiocParallel_1.48.1         DelayedArray_0.40.0        
[31] abind_1.4-8                 locfit_1.5-9.12             tidyselect_1.2.1           
[34] stringi_1.8.9               labeling_0.4.3              grid_4.6.1                 
[37] SparseArray_1.14.0          cli_3.6.6                   magrittr_2.0.5             
[40] S4Arrays_1.14.3             utf8_1.2.6                  withr_3.0.3                
[43] scales_1.4.0                bit64_4.8.6                 XVector_0.54.0             
[46] matrixStats_1.6.0           bit_4.6.0                   cellranger_1.1.0           
[49] ragg_1.6.0                  hms_1.1.4                   GenomicRanges_1.66.0       
[52] IRanges_2.48.0              rlang_1.3.0                 Rcpp_1.1.2                 
[55] glue_1.8.1                  BiocGenerics_0.60.1         vroom_1.7.1                
[58] R6_2.6.1                    MatrixGenerics_1.26.0       systemfonts_1.3.6          
yaz008@besserwisser:~/Desktop/Archive/R/project$ Rscript analysis/iteration_1/analysis_slides.R
       
        mock IAV
  lean     4   8
  obese    4   9
18459 генов, 25 образцов. Дробных значений: 37284 из 461475 
calcNormFactors has been renamed to normLibSizes
Генов после фильтрации: 15835 
        total detected   top_ten       tmm
[1,] 30833453    16925 0.1070356 0.8813071
[2,] 34074097    17132 0.2356182 1.0890321
[1] 22.32 14.63  9.16  5.44  5.02
   animal      group      pc_one     pc_two
1     104   lean_IAV -31.5669536  -5.850145
2     108  obese_IAV  19.1157778  55.254457
3     111  obese_IAV -30.2374021  -8.962230
4     113 obese_mock -28.8632653 -15.506264
5     124   lean_IAV  -7.5384095  -7.445951
6     125  obese_IAV  18.7252524  13.340161
7     127  lean_mock -36.9483676   8.837017
8     130 obese_mock -37.5812367 -16.308703
9     135  obese_IAV -10.2302185   4.719693
10    148   lean_IAV  31.4061777  41.960569
11    149  obese_IAV -40.1373583  -6.615370
12    156   lean_IAV  43.6738075  15.215492
13    157 obese_mock  -0.6444007 -19.961771
14    432  lean_mock -32.2663281 -30.971192
15    435 obese_mock  68.5343731 -63.368379
16    448  obese_IAV  31.5919844  25.592130
17    454   lean_IAV  42.9284811   3.993232
18    457   lean_IAV  26.1858215 -12.340533
19    460  obese_IAV  13.2346829  -3.717456
20    461   lean_IAV -31.9126635  25.171425
21    465   lean_IAV   6.1896478   4.172939
22    466  obese_IAV -18.7691554  18.769943
23    474  lean_mock  16.6094203 -10.180905
24    486  obese_IAV -21.6401168  17.909140
25    487  lean_mock  10.1404495 -33.707300
analysis/iteration_1/figures_slides/01_qc.png
analysis/iteration_1/figures_slides/02_pca.png
voomLmFit is now recommended over voom
# A tibble: 4 × 7
  comparison  tested significant    up  down total    min_fdr
  <chr>        <int>       <int> <int> <int> <int>      <dbl>
1 baseline     15835           3     2     1     3 0.000160  
2 interaction  15835           2     1     1     2 0.0464    
3 lean         15835          30    12     7    19 0.00000139
4 obese        15835          18     2    10    12 0.00534   
       
        FALSE  TRUE
  FALSE 15804    12
  TRUE     19     0
# A tibble: 6 × 10
  id        symbol       comparison  effect    low     high statistic p_value    fdr hit  
  <chr>     <chr>        <chr>        <dbl>  <dbl>    <dbl>     <dbl>   <dbl>  <dbl> <lgl>
1 100037286 ARNTL        interaction  1.54   0.990  2.09         5.78 5.86e-6 0.0464 TRUE 
2 110259967 LOC110259967 interaction -4.43  -5.97  -2.88        -5.90 4.38e-6 0.0464 TRUE 
3 100626432 SNRPN        interaction -0.468 -0.673 -0.262       -4.69 9.03e-5 0.476  FALSE
4 110260059 CYS1         interaction -1.12  -1.64  -0.609       -4.50 1.47e-4 0.584  FALSE
5 100037992 PSMB7        interaction -0.330 -0.652 -0.00811     -2.12 4.49e-2 0.603  FALSE
6 100037993 RPL10A       interaction -0.396 -0.675 -0.118       -2.94 7.15e-3 0.603  FALSE
calcNormFactors has been renamed to normLibSizes
voomLmFit is now recommended over voom
converting counts to integer mode
[1] "Intercept"                  "physique_obese_vs_lean"     "infection_IAV_vs_mock"     
[4] "physiqueobese.infectionIAV"
# A tibble: 3 × 7
  comparison   voom rounded_voom changed deseq shared deseq_bh
  <chr>       <int>        <int>   <int> <int>  <int>    <int>
1 interaction     2            2       0     6      2        8
2 lean           19           19       0    94     19      200
3 obese          12           12       0   367     12      532
# A tibble: 2 × 7
  symbol       effect    low  high    fdr deseq_fc deseq_fdr
  <chr>         <dbl>  <dbl> <dbl>  <dbl>    <dbl>     <dbl>
1 ARNTL          1.54  0.990  2.09 0.0464     1.44 0.00559  
2 LOC110259967  -4.43 -5.97  -2.88 0.0464    -4.71 0.0000387
[1] 0.2226884
analysis/iteration_1/figures_slides/03_effects.png
analysis/iteration_1/figures_slides/04_genes.png
# A tibble: 2 × 3
  symbol       effect    fdr
  <chr>         <dbl>  <dbl>
1 ARNTL          1.54 0.0464
2 LOC110259967  -4.43 0.0464
        100037286 110259967
Min.       317.00    2.4400
1st Qu.    792.00    4.8800
Median    1240.00    8.4800
Mean      1119.92   18.4148
3rd Qu.   1452.00   25.5500
Max.      1624.00   59.6000
Фон: 6089 генов. Категорий: 3010 
# A tibble: 4 × 4
# Groups:   method [2]
  method comparison annotated discoveries
  <chr>  <chr>          <int>       <int>
1 deseq  lean              37           0
2 deseq  obese            152          13
3 voom   lean               7           0
4 voom   obese              7           0
# A tibble: 4 × 9
  method comparison go_id       size     n annotated expected            p       fdr
  <chr>  <chr>      <chr>      <int> <int>     <int>    <dbl>        <dbl>     <dbl>
1 deseq  obese      GO:0051607    80    13       152   2.00   0.0000000652 0.0000491
2 deseq  lean       GO:0051607    80     0        37   0.486  1            1        
3 voom   lean       GO:0051607    80     0         7   0.0920 1            1        
4 voom   obese      GO:0051607    80     0         7   0.0920 1            1        
# A tibble: 10 × 4
   go_id      term                                                               n     fdr
   <chr>      <chr>                                                          <int>   <dbl>
 1 GO:0009607 response to biotic stimulus                                       31 3.02e-5
 2 GO:0043207 response to external biotic stimulus                              30 3.02e-5
 3 GO:0051707 response to other organism                                        30 3.02e-5
 4 GO:0051607 defense response to virus                                         13 4.91e-5
 5 GO:0140546 defense response to symbiont                                      24 8.35e-5
 6 GO:0044419 biological process involved in interspecies interaction betwe…    30 8.62e-5
 7 GO:0045087 innate immune response                                            23 8.62e-5
 8 GO:0098542 defense response to other organism                                25 1.75e-4
 9 GO:0009615 response to virus                                                 13 1.75e-4
10 GO:0006952 defense response                                                  30 1.04e-3
analysis/iteration_1/figures_slides/05_go.png
# A tibble: 4 × 5
# Groups:   physique [2]
  physique infection     n   mean     sd
  <fct>    <fct>     <int>  <dbl>  <dbl>
1 lean     mock          4 -0.253 0.362 
2 lean     IAV           8  0.127 0.307 
3 obese    mock          4 -0.377 0.0818
4 obese    IAV           9  0.167 0.412 
  estimate      2.5 %     97.5 %          p 
 0.1634399 -0.4430705  0.7699503  0.5811328 
analysis/iteration_1/figures_slides/06_score.png
# A tibble: 2 × 2
  sample_title    delta
  <chr>           <dbl>
1 lean-mock_127 0.00395
2 lean-mock_487 0.273  
      NGenes Correlation Direction    PValue
virus     80   0.1317561        Up 0.6780822
15549 генов с координатами, 492 окон
# A tibble: 4 × 5
# Groups:   method [2]
  method comparison mapped min_fdr  hits
  <chr>  <chr>       <int>   <dbl> <int>
1 deseq  lean           93  1          0
2 deseq  obese         360  0.311      0
3 voom   lean           19  0.0945     0
4 voom   obese          12  0.335      0
analysis/iteration_1/figures_slides/07_genome.png
analysis/iteration_1/figures_slides/08_heatmap.png
analysis/iteration_1/figures_slides/09_overlap.png
 
Warning: The system is configured to read the RTC time in the local time zone.
         This mode cannot be fully supported. It will create various problems
         with time zone changes and daylight saving time adjustments. The RTC
         time is never updated, it relies on external facilities to maintain it.
         If at all possible, use RTC in UTC by calling
         'timedatectl set-local-rtc 0'.
R version 4.6.1 (2026-06-24)
Platform: x86_64-redhat-linux-gnu
Running under: Fedora Linux 44 (KDE Plasma Desktop Edition)

Matrix products: default
BLAS/LAPACK: FlexiBLAS OPENBLAS-OPENMP;  LAPACK version 3.12.1

locale:
 [1] LC_CTYPE=en_US.UTF-8    LC_NUMERIC=C            LC_TIME=en_US.UTF-8    
 [4] LC_COLLATE=en_US.UTF-8  LC_MONETARY=en_US.UTF-8 LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8    LC_NAME=C               LC_ADDRESS=C           
[10] LC_TELEPHONE=C          LC_MEASUREMENT=C        LC_IDENTIFICATION=C    

time zone: Europe/Moscow
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] edgeR_5.0.1   limma_4.0.1   ggplot2_4.0.5 readr_2.2.0   stringr_1.6.0 purrr_1.3.0  
[7] tidyr_1.3.2   dplyr_1.2.1  

loaded via a namespace (and not attached):
 [1] SummarizedExperiment_1.44.0 gtable_0.3.6                ggrepel_0.9.8              
 [4] lattice_0.22-9              Biobase_2.74.1              tzdb_0.5.0                 
 [7] vctrs_0.7.4                 tools_4.6.1                 generics_0.1.4             
[10] stats4_4.6.1                parallel_4.6.1              tibble_3.3.1               
[13] pkgconfig_2.0.3             Matrix_1.7-5                RColorBrewer_1.1-3         
[16] S7_1.0.1                    S4Vectors_0.52.1            readxl_1.6.0               
[19] lifecycle_1.0.5             compiler_4.6.1              farver_2.1.2               
[22] textshaping_1.1.0           statmod_1.5.3               DESeq2_1.54.2              
[25] Seqinfo_1.4.0               codetools_0.2-20            pillar_1.11.1              
[28] crayon_1.5.3                BiocParallel_1.48.1         DelayedArray_0.40.0        
[31] abind_1.4-8                 locfit_1.5-9.12             tidyselect_1.2.1           
[34] stringi_1.8.9               labeling_0.4.3              grid_4.6.1                 
[37] SparseArray_1.14.0          cli_3.6.6                   magrittr_2.0.5             
[40] S4Arrays_1.14.3             utf8_1.2.6                  withr_3.0.3                
[43] scales_1.4.0                bit64_4.8.6                 XVector_0.54.0             
[46] matrixStats_1.6.0           bit_4.6.0                   cellranger_1.1.0           
[49] ragg_1.6.0                  hms_1.1.4                   GenomicRanges_1.66.0       
[52] IRanges_2.48.0              rlang_1.3.0                 Rcpp_1.1.2                 
[55] glue_1.8.1                  BiocGenerics_0.60.1         vroom_1.7.1                
[58] R6_2.6.1                    MatrixGenerics_1.26.0       systemfonts_1.3.6  
```
