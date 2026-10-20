"""printed_inputs.py -- the printed INPUTS used by task T29, as SymPy objects with their sources.

Task T29 of the blind audit of the conformally coupled (CC) scalar papers:
  Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2;
  Paper B = same authors, arXiv:1704.05880v3;
  Paper C = same authors, arXiv:1708.01831v3 (10 Jul 2018) = Phys. Rev. D 96, 105003 (2017).
Scope: Schwinger-Keldysh (SK) mode equation C (14)-(27), late-time particular solutions C (28)-(33),
local one-loop correction C (44), and the physical-frame equations A (130)-(133), B (2), (177)-(178).

Only INPUTS are stored here.  The printed TARGETS are in printed_targets.py and are used only for the final
comparison (compare.py); derived.py never imports printed_targets.py.

All entries were read from page renders (150, 300 and 400 dpi) of the arXiv versions named above.

The dictionary INPUTS is what derived.assemble() takes.  To propagate a correction of an input, copy INPUTS,
change the entry, and call derived.assemble() again (see check_input_variants.py).

Conventions used to encode the inputs
-------------------------------------
* eta < 0 is conformal time, a(eta) = -1/(H eta) [C (2), A (4)], eta_i = -1/H [C text below (20)].
* A plane wave F(eta) exp(i k.x) is represented by its eta-dependent factor F(eta); Lap -> -k^2.
* eps = 1/(4 pi)^2 is the normalisation of the finite local logarithms in C (43).
"""
import sympy as sp

# ---------------------------------------------------------------------------------------------
# symbols
# ---------------------------------------------------------------------------------------------
H, k = sp.symbols('H k', positive=True)
eps = sp.Symbol('epsilon', positive=True)          # = 1/(4 pi)^2 in C (43)
Dc1, Dc2, Dc3, Dc4 = sp.symbols('Delta_c1 Delta_c2 Delta_c3 Delta_c4', real=True)
kappa, G = sp.symbols('kappa G', positive=True)
D = sp.Symbol('D', positive=True)

EPS_VALUE = 1/(4*sp.pi)**2                           # numerical meaning of eps

INPUTS = {
    # C (2) = A (4): a(eta) = -1/(H eta).  Encoded as a flag (the formula is hard-wired in derived.a_of).
    'a_of_eta': '-1/(H*eta)',

    # C (12), p. 3:  Box = a^-2 [ -d_0^2 - 2 a H d_0 + Lap ]   (D = 4 de Sitter d'Alembertian).
    # Encoded as (c_tt, c_t, c_lap) in  a^-2 [c_tt d_0^2 + c_t a H d_0 + c_lap Lap].
    'box': (sp.Integer(-1), sp.Integer(-2), sp.Integer(1)),

    # C (9), p. 2 (= A (2), B (1) in form):  d(sqrt(-g~) g~ d) phi~ - (1/6) phi~ R~ - int d^4x' M^2 phi~' = 0.
    # 'eq9_sign' is the coefficient of  int d^4x' M^2(x;x') phi~(x')  in the equation.
    'eq9_sign': sp.Integer(-1),
    # C (9): coefficient of phi~ R~ (the D = 4 value of xi = (D-2)/(4(D-1))).
    'eq9_xi': sp.Rational(1, 6),
    # C (8): rescaled background metric g~ = eta + kappa h, flat at h = 0 (used for footnote 1, R~_0 = 0).
    'background_flat': True,

    # C (43) = C (11), p. 6 / p. 2:  the local part of -iM^2_ren is  + i kappa^2 a^2 ( ... ) delta^4(x-x').
    # 'local_prefactor' is the sign/phase in front of  i kappa^2 a^2 (...)  (printed +1, i.e. +i kappa^2 a^2).
    'local_prefactor': sp.Integer(1),

    # C (43): coefficients of the local structures WITHOUT ln(aa'), multiplying  i kappa^2 a^2 (...) delta^4:
    #   'box2'  : Box^2              <- Delta c1
    #   'H2box' : H^2 Box            <- Delta c2
    #   'H4'    : H^4                <- Delta c3   and   + 2 eps   (finite term "[2 - 6 ln(aa')] H^4")
    #   'lap'   : (H^2/a^2) Lap      <- Delta c4
    #   'd0box' : (H/a) d_0 Box      <- 4 Delta c1
    #   'd0'    : (H^3/a) d_0        <- (9/40) eps (finite term "[9/40 + (11/2) ln(aa')] H^3 d_0 / a")
    # All operators act on delta^4(x-x') with respect to x; scale factors (and ln(aa')) stand to their left.
    'local_A': {
        'box2': Dc1,
        'H2box': Dc2,
        'H4': Dc3 + 2*eps,
        'lap': Dc4,
        'd0box': 4*Dc1,
        'd0': sp.Rational(9, 40)*eps,
    },
    # C (43): coefficients of the same structures multiplied by ln(aa'):
    #   (11/4) ln(aa') H^2 Box ;  (11/2) ln(aa') H^3 d_0 / a ;  -6 ln(aa') H^4 ;  -(3/2) ln(aa') (H^2/a^2) Lap
    'local_B': {
        'H2box': sp.Rational(11, 4)*eps,
        'd0': sp.Rational(11, 2)*eps,
        'H4': -6*eps,
        'lap': -sp.Rational(3, 2)*eps,
    },

    # C (13) = A (33) = B (31):  y = a a' H^2 { |x-x'|^2 - (|eta-eta'| - i delta)^2 }  (time-ordered).
    'y_def': 'a*ap*H**2*(r**2 - (abs(eta-etap) - I*delta)**2)',

    # B (32) = A (63): rescaled CC propagator  i Delta_cf = (a a')^{D/2-1} F(y),
    #   F(y) = H^{D-2} Gamma(D/2-1) / (4 pi)^{D/2} (4/y)^{D/2-1}.  (Used for (15)-(18) via the Wightman function.)
    'F_of_y': 'H**(D-2)*gamma(D/2-1)/(4*pi)**(D/2)*(4/y)**(D/2-1)',

    # A (3) / C (1): conformal coupling xi = (D-2)/(4(D-1)) and Lambda = (D-1) H^2; de Sitter R = D(D-1) H^2.
    'xi_D': (D - 2)/(4*(D - 1)),
    'R_dS': D*(D - 1)*H**2,

    # C (3): kappa^2 = 16 pi G.
    'kappa2': 16*sp.pi*G,

    # KW08 SK rule below (II.19), re-derived and audited in the prior Ch. 9 (finding E5, D24):
    #   -iM^2_{+-}(x;x') = sk_pm_sign * [ nonlocal part of -iM^2_{++}(x;x') ]_{y -> y_{+-}},
    #   with no delta-function (local) terms (sk_pm_local = 0).
    'sk_pm_sign': sp.Integer(-1),
    'sk_pm_local': 0,

    # C text below (20): eta_i = -1/H (a(eta_i) = 1); Bunch-Davies state at eta_i.
    'eta_i': '-1/H',

    # ---------------- assumptions / reading choices (not printed; flagged in the notes) --------------------
    # Bunch-Davies positive frequency of the tree mode (sign of i k eta in the exponent): -1.
    'u0_exponent_sign': sp.Integer(-1),
    # Reading of the products  ln(aa') x (x-derivative operator) delta^4(x-x')  in C (43):
    #   'L' (literal, primary): ln(a a') is a function of x and x' standing to the left of the operator; the
    #        operator acts on delta^4(x - x') with respect to x.  As a distribution this is unambiguous and gives
    #        int d^4x' ln(aa') O_x delta^4(x-x') F(x') = ln a(eta) O F(x) + O[ln a F](x).
    #   'S': ln(aa') -> 2 ln a is set first, and the operator acts on F only:  2 ln a O F.
    #   'R': the operator acts on everything:  O[2 ln a F].
    'log_reading': 'L',
    # Override of the coefficient c of H d_t in the physical-time operator (None = use the derived value).
    # Used to propagate the PRINTED operator of C (27) (c = 3) as a variant.
    'c_override': None,
}

# Sources (page numbers in the arXiv PDFs):
SOURCES = {
    'a_of_eta': 'C (2) p. 2; A (4) p. 2',
    'box': 'C (12) p. 3',
    'eq9_sign': 'C (9) p. 2 (same form: A (2) p. 1, B (1) p. 1)',
    'eq9_xi': 'C (9) p. 2',
    'background_flat': 'C (8) p. 2',
    'local_prefactor': 'C (43) p. 6 = C (11) p. 2',
    'local_A': 'C (43) p. 6 = C (11) p. 2',
    'local_B': 'C (43) p. 6 = C (11) p. 2',
    'y_def': 'C (13) p. 3; A (33) p. 5; B (31)',
    'F_of_y': 'B (32) p. 5; A (63)',
    'xi_D': 'C (1) p. 2; A (3)',
    'R_dS': 'de Sitter, Lambda = (D-1)H^2 of C (1)',
    'kappa2': 'C (3) p. 2',
    'sk_pm_sign': 'KW08 rule below (II.19); prior audit Ch. 9, E5/D24',
    'sk_pm_local': 'KW08 rule below (II.19); prior audit Ch. 9, E5/D24',
    'eta_i': 'C p. 4, text below (20)',
    'u0_exponent_sign': 'assumption (Bunch-Davies positive frequency)',
    'log_reading': 'assumption (reading of C (43)); L is the literal distributional meaning',
    'c_override': 'variant switch (None = derived)',
}

if __name__ == '__main__':
    for key, val in INPUTS.items():
        print(f'{key:18s} = {val}    [{SOURCES[key]}]')
