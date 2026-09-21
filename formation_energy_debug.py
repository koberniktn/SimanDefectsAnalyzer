from defect_analyzer import SmartDefectsAnalyzer

SDA_LiH2N = SmartDefectsAnalyzer('LiH2N', '8TZ6AudDxDMLu8h9eCu7LUKMCAA7sTOM', energy_threshold_for_defects=1.5)
SDA_LiH2N = SDA_LiH2N.load_results(file_path='/Users/irinabrodyagina/Desktop/defects_clean/LiH2N/SDI_Li2HN_all.pkl')

SDA_LiH2N.get_formation_energies(limit_type='H-rich')