# How Small a Prostate Lesion Can PSMA PET/MRI Detect?

**BENG 280B, UC San Diego (2026) · Team project**

PSMA PET/MRI finds prostate cancer by imaging tumors that take up a PSMA-targeted radiotracer. PET images are blurry, so small lesions lose contrast and can disappear into background noise. This project estimates the **smallest lesion diameter PET can detect** under realistic conditions, using 3 complementary analyses.

| Analysis | Approach | Language |
|---|---|---|
| 1 | Simulated lesions inside a prostate outline drawn on a real TCGA-PRAD MRI scan, then measured detectability (d′ and ROC AUC) | MATLAB |
| 2 | Simulated a 2D pelvis phantom and measured contrast recovery as lesion size changes | MATLAB |
| **3** | **Built detectability curves for 6 published PSMA PET studies using a PET physics model and the Rose criterion** | **Python** |

---

## Analysis 3: PSMA detectability curves (Sakshi Mohta)

### Question

For each of 6 published PSMA PET studies, what is the smallest prostate lesion that could be detected? What share of a typical patient population's lesions is that large enough to see?

### Method

**Step 1: Lesion size cohort.** I generated a **synthetic cohort of 751 lesions**, with sizes drawn from log-normal distributions calibrated to published PSMA PET/MRI series: Zamboglou 2020, Fendler 2016, Burger 2019, Papp 2021, and MRI-occult lesion series. The cohort's median diameter is 13.1 mm (IQR 8.6–19.0 mm). Its percentiles mark clinically meaningful size ranges, such as the PSMA detection floor and MRI-occult lesions.

**Step 2: Literature parameters.** I collected scanner resolution (FWHM) and lesion-to-background ratio (LBR) for 6 studies covering 3 tracers:

| Study | Tracer | FWHM (mm) | LBR | PMID |
|---|---|---|---|---|
| Papp 2021 | ⁶⁸Ga-PSMA-11 | 3.5 | 4.1 | 33341915 |
| Burger 2019 | ⁶⁸Ga-PSMA-11 | 3.5 | 3.6 | 30683764 |
| Ghezzo 2024 | ⁶⁸Ga-PSMA-11 | 4.0 | 2.8 | 37897615 |
| Ghezzo 2026 | ⁶⁸Ga-PSMA-11 | 3.5 | 3.5 | 41266247 |
| Mirshahvalad 2025 | ¹⁸F-DCFPyL | 3.5 | 4.4 | 39847533 |
| Duan 2024 | ⁶⁸Ga-PSMA-R2 | 4.0 | 2.7 | 38664016 |

**Step 3: PET physics model.** For each study, I calculated signal-to-noise ratio as a function of lesion diameter *d*:

```
FWHM_eff  = √(FWHM² + 2.5²)                    # add 2.5 mm of pelvic motion blur
RC_3D(d)  = erf(d / (2√2·σ_eff))³               # 3D partial-volume loss for a sphere
SNR(d)    = (LBR·RC_3D(d) − 1) · (d / FWHM_eff)^1.5 / 0.20   # clinical noise CoV = 20%
```

A lesion counts as **possibly detectable** at SNR ≥ 3 and **reliably detectable** at SNR ≥ 5 (Rose criterion). The smallest diameter that crosses each threshold is the detection limit, d_min.

### Results

| Study | Tracer | d_min, possible (SNR ≥ 3) | d_min, reliable (SNR ≥ 5) | Cohort lesions at or above reliable d_min |
|---|---|---|---|---|
| Mirshahvalad 2025 | ¹⁸F-DCFPyL | 4.0 mm | **4.4 mm** | 96.0% |
| Papp 2021 | ⁶⁸Ga-PSMA-11 | 4.1 mm | **4.5 mm** | 95.3% |
| Burger 2019 | ⁶⁸Ga-PSMA-11 | 4.3 mm | **4.7 mm** | 94.0% |
| Ghezzo 2026 | ⁶⁸Ga-PSMA-11 | 4.4 mm | **4.8 mm** | 94.0% |
| Ghezzo 2024 | ⁶⁸Ga-PSMA-11 | 5.3 mm | **5.8 mm** | 88.8% |
| Duan 2024 | ⁶⁸Ga-PSMA-R2 | 5.4 mm | **5.9 mm** | 88.4% |

- Reliable detection limits fall between **4.4 and 5.9 mm**, which matches clinical reports that lesions under about 5 mm are often missed.
- Higher lesion-to-background contrast mattered most. The 2 studies with the lowest LBR (2.7–2.8) and coarser resolution (4.0 mm) had detection limits about 1.4 mm larger than the best case. Their limits would miss about 7–8% more of the cohort's lesions.

![PSMA detectability curves](psma_detectability_curves_v4.png)

The script produces a 6-panel figure:

| Panel | Shows |
|---|---|
| A | Recovery coefficient vs. lesion diameter for each study |
| B | SNR vs. lesion diameter, with Rose thresholds and lesion-size zones |
| C | Detection limit vs. scanner resolution across a range of LBR values |
| D | Heat map of SNR for each study at key cohort lesion sizes |
| E | Detection limit vs. background noise |
| F | Studies ranked by detection limit, with cohort coverage |

### Run it

```bash
pip install numpy pandas matplotlib scipy
python generate_psma_curves.py
```

The script saves `psma_detectability_curves_v4.png` and prints the cohort percentiles, literature parameters and detection limits to the console.

---

## Analysis 1: Observer-based detectability on real MRI anatomy

- Loaded a T2 axial MRI series from the **TCGA-PRAD** collection (The Cancer Imaging Archive) and manually outlined the prostate.
- Inserted lesions at random positions in the prostate, sweeping **1–24 mm** in diameter and lesion-to-background contrast from **1.5 to 20**, with 400 noisy realizations per combination.
- Applied a 5 mm FWHM Gaussian blur and Poisson noise, then scored each image with a matched-filter observer to calculate **d′** and a **bootstrapped ROC AUC**.
- Modeled detectability (AUC ≥ 0.8) against size and contrast with **logistic regression**, and tested their effects with a **two-way ANOVA**.

## Analysis 2: Contrast recovery in a pelvis phantom

- Built a 2D digital phantom (256 × 256 pixels, 160 mm field of view) with pelvis, prostate and lesion regions. The true lesion-to-prostate contrast was 4.0.
- Blurred it with a Gaussian point-spread function, added Poisson noise (50 Monte Carlo runs), and measured the **contrast recovery coefficient (CRC)** for lesions **2–10 mm** in diameter.

---

## Tools

Python (NumPy, SciPy, pandas, Matplotlib) · MATLAB (Image Processing and Statistics toolboxes) · TCGA-PRAD MRI data from The Cancer Imaging Archive

## Team
Sardor Danier worked on Analysis 1. 
<br>
Deepta Bhardwaj worked on Analysis 2. 
<br>
Sakshi Mohta worked on Analysis 3.
