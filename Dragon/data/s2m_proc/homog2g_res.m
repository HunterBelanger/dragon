%% Trimmed excerpt of a SERPENT 2.1.32 result file, kept in the DRAGON5
%% test suite as input for case 2 of data/s2m.x2m.
%%
%% Homogeneous UO2 / light water medium, reflected: the simplest cell DRAGON
%% and SERPENT can share, with no geometry to model, so that only the
%% multigroup treatment can differ. 50/50 by volume of 2.5 %% enriched UO2 and
%% light water, condensed into 2 groups at 0.625 eV, B1 fundamental mode
%% (set fum), 40 million active histories, fixed seed.
%%
%% JEFF-3.1.1 -- the same evaluation as the draglibJeff3p1p1SHEM295 library.

VERSION                   (idx, [1: 14])  = 'Serpent 2.1.32' ;
TITLE                     (idx, [1:  9])  = 's2m_homog' ;
POP                       (idx, 1)        = 40000 ;
CYCLES                    (idx, 1)        = 1000 ;
SEED                      (idx, 1)        = 1234567890 ;
ANA_KEFF                  (idx, [1:   6]) = [  1.17897E+00 0.00017  1.17053E+00 0.00017  8.46915E-03 0.00267 ];
IMP_KEFF                  (idx, [1:   2]) = [  1.17914E+00 8.8E-05 ];
MACRO_NG                  (idx, 1)        = 2 ;
MACRO_E                   (idx, [1:   3]) = [  1.00000E+37  6.25000E-07  0.00000E+00 ];
INF_KINF                  (idx, [1:   2]) = [  1.17843E+00 0.00021 ];
INF_FLX                   (idx, [1:   4]) = [  3.99674E+01 0.00015  4.42520E+00 0.00014 ];
INF_FISS_FLX              (idx, [1:   4]) = [  0.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
INF_TOT                   (idx, [1:   4]) = [  5.15427E-01 3.3E-05  1.19947E+00 4.6E-05 ];
INF_ABS                   (idx, [1:   4]) = [  1.25377E-02 0.00012  1.12671E-01 9.7E-05 ];
INF_NSF                   (idx, [1:   4]) = [  8.08177E-03 8.6E-05  1.92807E-01 1.0E-04 ];
INF_TRANSPXS              (idx, [1:   4]) = [  2.31354E-01 7.9E-05  8.25160E-01 9.3E-05 ];
INF_DIFFCOEF              (idx, [1:   4]) = [  1.44080E+00 7.9E-05  4.03962E-01 9.3E-05 ];
INF_CHIT                  (idx, [1:   4]) = [  1.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
INF_CHIP                  (idx, [1:   4]) = [  1.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
INF_CHID                  (idx, [1:   4]) = [  1.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
INF_S0                    (idx, [1:   8]) = [  4.90340E-01 3.4E-05  1.25494E-02 0.00014  6.59926E-04 0.00356  1.08613E+00 6.0E-05 ];
INF_SP0                   (idx, [1:   8]) = [  4.90380E-01 3.4E-05  1.25494E-02 0.00014  6.59926E-04 0.00356  1.08613E+00 6.0E-05 ];
B1_KINF                   (idx, [1:   2]) = [  1.17325E+00 0.00020 ];
B1_KEFF                   (idx, [1:   2]) = [  1.00000E+00 3.8E-09 ];
B1_B2                     (idx, [1:   2]) = [  2.98896E-03 0.00130 ];
B1_FLX                    (idx, [1:   4]) = [  4.01834E+01 0.00014  4.20919E+00 0.00012 ];
B1_TOT                    (idx, [1:   4]) = [  5.10849E-01 3.2E-05  1.19880E+00 4.5E-05 ];
B1_ABS                    (idx, [1:   4]) = [  1.22473E-02 0.00012  1.12545E-01 9.6E-05 ];
B1_NSF                    (idx, [1:   4]) = [  7.98228E-03 8.3E-05  1.92583E-01 9.9E-05 ];
B1_DIFFCOEF               (idx, [1:   4]) = [  1.34427E+00 6.9E-05  4.45638E-01 9.2E-05 ];
B1_CHIT                   (idx, [1:   4]) = [  1.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
B1_CHID                   (idx, [1:   4]) = [  1.00000E+00 0.0E+00  0.00000E+00 0.0E+00 ];
B1_S0                     (idx, [1:   8]) = [  4.86602E-01 3.3E-05  1.19993E-02 0.00012  6.63493E-04 0.00356  1.08558E+00 5.9E-05 ];
B1_SP0                    (idx, [1:   8]) = [  4.86642E-01 3.3E-05  1.19993E-02 0.00012  6.63493E-04 0.00356  1.08558E+00 5.9E-05 ];
