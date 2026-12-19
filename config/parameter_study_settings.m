function study=parameter_study_settings()
%PARAMETER_STUDY_SETTINGS Settings for the Table 6.1 parameter studies.
% The alpha study compares the theoretical reference with larger fixed
% values. The eta study uses the selected fixed alpha.
study.theory_delta=0.3;
study.alpha_candidates=[1e-3,1e-2,1e-1];
study.eta_candidates=[1e-4,1e-5,1e-6,1e-7];
study.ilu_droptol_candidates=[1e-2,3e-3,1e-3,1e-4];
study.alpha_grid=[31,32];
study.eta_grid=[63,64];
study.ilu_grid=[32,32];
study.repetitions=3;
study.approved_alpha=1e-2; % Fixed alpha for the eta study.
study.approved_delta=0.1; % Supplementary ILUTP parameter.
study.approved_eta=1e-6; % Used only by calibrate_ilu; direct paper runs use cfg.eta_base.
study.approved_ilu_droptol=1e-3; % Value used by the supplementary ILUTP study.
study.note=['The alpha and eta studies provide the Table 6.1 sensitivity data. ', ...
    'The ILUTP study reports drop-tolerance sensitivity.'];
end
