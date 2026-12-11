| Subject | Source block | Native pixel (mm) | Slices | Coarse grid RMSE (HU) | Fine grid RMSE (HU) |
|:------|:----------------------|:--------------|------:|---------------:|---------------:|
| VHP-F | head (finest native) | 0.488281 | 209 | 33 | 0 |
| VHP-F | intermediate | 0.722656–0.859375 | 661 | 21–33 | 11–18 |
| VHP-F | trunk and limbs at 0.9375 mm | 0.9375 | 864 | 0 | 15–19 |
| VHP-M | head (finest native) | 0.527344 | 231 | 36 | 0 |
| VHP-M | intermediate | 0.78125 | 24 | 23 | 14 |
| VHP-M | trunk and limbs at 0.9375 mm | 0.9375 | 1,622 | 0 | 19–29 |

Table: Round trip of the CT grids. Every 5th slice of each source block is interpolated from the grid back to the pixel centres of its source slice and compared with the source inside the body. RMSE is the mean over the sampled slices; a range spans the IDC series of the block. 0 means the slices are copied exactly (`reports/ct_grid_eval.csv`). {#tbl:grid}
