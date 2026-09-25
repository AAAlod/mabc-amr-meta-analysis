# Optional figure redraws

`redraw_endpoint_forests.py` reads `Analysis_Endpoints` from Supplementary file 2 and draws endpoint-level AMK and clarithromycin forest panels. It computes Wilson intervals for displayed study estimates; it does not refit a pooled model. After the R workflow, `redraw_main_subspecies.py` reads the local `output/targeted_extension_20260920/CLR_Subspecies_GLMM.csv` result and redraws the day-14 subspecies summary. The scripts write images under ignored local figure directories. They require Python, `openpyxl` and `Pillow`.
