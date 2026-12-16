
This readme is a brief explanation on how to run the two age models and interpret the 
results that are presented in "Comparative Age Modeling for Greenland Halibut Using 
Otolith Image Transect Spectra and Constrained Multimodal Cohort Fitting".

Tornquist et al. (2026)


- - The Multimodal Model:

Code: multimodal.py
Required data: df_ghl_lengthfreq_nuup.csv 
Description: The defined functions that need to be compiled before running the model 
			 make up the first 226 rows. Execute the model from row 234. Options are
			 available in the fitting function, as well as within the code.

Code: multimodal_results.R
Required data: The output from multimodal.py, saved & zip-packed as MM_output.zip 
               + df_ghl_lengthfreq_nuup.csv
Description: Produces the resulting data for the multimodal model, including plots. 


- - The Transect CWT Model:

Code: transectspectrum_ghl_in/offshore.R
Required data: All transect profiles, saved in the folders 
			   "\transects_ghl_ginr_off\inshore\" in the [Ship]-[ID]-profile.csv format
               Note, folders have been zip-packed in the repository
Description: Produces the resulting data for the CWT model, including plots of the CWT 
			 spectrum and the transect profile brightness.


- - Statistical Analysis:

Code: agemodelstatistics_ghl.R
Required data: Outputs from multimodal_results.R (df_mm_jan01.csv),
			   transectspectrum_ghl_in\offshore.R (df_cwt_in.csv & df_cwt_off.csv) and
			   age reading data (df_inshore_readings.csv & df_offshore_readings.csv)
Description: 1) Read all data files (rows 1-113)
			 2) Select one of the cases to scrutinize (rows 117-150)
			 3) Scrutinization goes to row 250, including saving the statistics files.
				These are manually imported into tables, which are presented in the article.
			 4) Plotting procedures for comparing length-at-age values take up the 
				remaining code.


Run with software:

Python, version 3.12 - required libraries: numpy,pandas,scipy
R, version 4.5.2 - required libraries: ggplot2,pracma,purrr,r_lang,WaveletComp

