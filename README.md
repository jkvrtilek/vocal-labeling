# vocal-labeling

### This project is in progress. Please contact Julia Vrtilek (jkvrtilek@gmail.com) and Gerald Carter (gcarter1640@gmail.com) for more information.
### README last updated August 2026.

<img src="https://user-images.githubusercontent.com/13193023/92195916-49f4b600-ee2b-11ea-90f3-75c0eea7e1b0.png" width="50px"/>

Scripts used for analyses are provided here in R format (.R extension).
Data to reproduce these results are provided here in RDS format (.RDS extension).

This folder or directory has 3 scripts that should be run sequentially:

1. 01_transform_acoustic_measures_XX.R

	- INPUTS: spectro_analysis_2025-11-16.RDS, fundfreq_measures_2025-05-08.RDS, not_batcalls
	- Combines results from warbleR::spectro_analysis and fundamental frequency contour summary measures into one data frame.
	- Removes sounds that are not contact calls.
	- Makes heatmap of calls per directed dyad.
	- Scales all numeric variables to remove units.
	- PRODUCTS: results/heatmap.pdf, vocal_data_2024-pairs_XXXX-XX-XX_transformed.RDS

2. 02_recipient_DFAs_XX.R

	- INPUT: vocal_data_2024-pairs_XXXX-XX-XX_transformed.RDS
	- Within each caller, performs discriminant function analysis assigning calls to receiver. 
	- Within each caller, performs discriminant function analysis assigning calls to session.
	- Within each caller, does a permutation test randomizing the "receiver" for each call.
	- PRODUCT: results/FigS2.pdf
	
3. 03_session_control_XX.R

	- INPUT: vocal_data_2024-pairs_XXXX-XX-XX_transformed.RDS
	- Within each of two bats with calls to 2+ bats in 2+ sessions:
	  - Trains DFA assigning calls to receiver, using ONLY calls from recording block in which the bat called the most
	  - Predicts receiver of all calls from OTHER recording blocks
	  - Does a permutation test randomizing recipients in the test data set
	- PRODUCT: results/Fig1.pdf 


Folders:
1. not_batcalls
    - Manually-selected spectrograms that are not bat calls.
    
2. results
    - heatmap: number of contact calls recorded in this study per caller-receiver pair.
    - FigS2: observed and expected accuracy of assigning calls to receiver and session.
    - Fig1: within each of two bats with calls to 2+ bats in 2+ sessions, shows observed and expected accuracy of assigning calls from the same caller to different receivers.
    