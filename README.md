# kimy
Code repository for Kim, Young-Im, et al.

Denoised images were analyzed using Python-based algorithms. Nuclei were segmented with the nuclei model in Cellpose (v1.0), and cell compartments were defined using the expand_labels function in scikit-image. To identify PLA foci, the PLA channel was processed with a spatial band-pass filter using difference_of_gaussians, and local maxima were detected with peak_local_max, both from scikit-image. PLA foci were then quantified for each cell.

Data was compiled using a custom R script.
