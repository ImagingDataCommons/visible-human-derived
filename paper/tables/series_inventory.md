| Series | Content | IOD | Instances | Columns × Rows | Pixel spacing (mm) | FoR | Size (GB) |
|-----:|:-----------------|:-----------------|--------------:|:-------------------|---------------:|:-------|------------:|
| 1001 | CT, coarse grid | CT Image | 1,734 / 1,877 | 518 × 516 / 522 × 552 | 0.9375 | 1 | 0.93 / 1.09 |
| 1002 | CT, coarse grid | Enhanced CT | 1 | 518 × 516 / 522 × 552 | 0.9375 | 1 | 0.93 / 1.08 |
| 1003 | CT, fine grid | CT Image | 1,734 / 1,877 | 996 × 992 / 929 × 984 | 0.488281 / 0.527344 | 1 | 3.43 / 3.44 |
| 1004 | CT, fine grid | Enhanced CT | 1 | 996 × 992 / 929 × 984 | 0.488281 / 0.527344 | 1 | 3.43 |
| 1101 | XC as acquired | Secondary Capture | 1,730 / 1,878 | 680 × 405 | 1.0 / 0.99 | 2 | 1.43 / 1.56 |
| 1102 | XC as acquired | MF True Color SC | 1 | 680 × 405 | 1.0 / 0.99 | 2 | 1.43 / 1.55 |
| 1103 | XC realigned | Secondary Capture | 1,730 / 1,878 | 680 × 405 | 1.0 / 0.99 | 3 | 1.44 / 1.56 |
| 1104 | XC realigned | MF True Color SC | 1 | 680 × 405 | 1.0 / 0.99 | 3 | 1.43 / 1.55 |
| 1105 | XC shifted to CT | Secondary Capture | 1,730 / 1,878 | 680 × 405 | 1.0 / 0.99 | 4 | 1.44 / 1.56 |
| 1106 | XC shifted to CT | MF True Color SC | 1 | 680 × 405 | 1.0 / 0.99 | 4 | 1.43 / 1.55 |
| 1107 | XC → CT registration | Spatial Registration | 1 | — | — | 3, 4 → 1 | <0.01 |

Table: The 22 series of VHP-WholeBody-Volumes, from the released files. Where VHP-F and VHP-M differ, values are given as VHP-F / VHP-M. Single-frame series have one instance per slice; multi-frame series are one instance. Every CT volume has 1,734 / 1,877 slices, and every cryosection (XC) volume 1,730 / 1,878. IOD: MF True Color SC is Multi-frame True Color Secondary Capture. Size in GB (10^9^ bytes). Frames of Reference (FoR), one set per subject: **1**, whole-body CT (new); **2**, cryosections as acquired (that of the IDC cryosection series); **3**, cryosections realigned (new); **4**, cryosections shifted to the CT (new). For series 1107 the FoR column gives the Frames of Reference it registers → the registered one. {#tbl:series}
