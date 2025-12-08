from defect_analyzer import SimanDefectsAnalyzer

SDA_Li2NH = SimanDefectsAnalyzer('Li2NH', '8TZ6AudDxDMLu8h9eCu7LUKMCAA7sTOM', energy_threshold_for_defects=1.5)
SDA_Li2NH = SDA_Li2NH.load_results(file_path='/Users/irinabrodyagina/Desktop/defects_clean/Li2NH/SDI_Li2HN_all.pkl')

SDA_Li2NH.get_formation_energies(limit_type='H-rich')