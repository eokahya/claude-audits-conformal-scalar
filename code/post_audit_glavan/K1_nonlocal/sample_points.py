"""Sample points for K1 (exact rationals; conformal coordinates, eta < 0).

Each point: label, eta, x (3 components), eta', x' (3 components), H, mu.
Three spacelike and three timelike separations, with different H and mu, including a short timelike
separation (P4) and a late-time, large-separation point (P6).
"""
POINTS = (
    # label  eta     x                      eta'     x'                       H      mu
    ('P1', '-1', ('3/10', '-1/5', '1/2'), '-3/5', ('-3/5', '-1/2', '7/10'), '1', '1'),          # spacelike
    ('P2', '-1/2', ('1/10', '1/5', '3/10'), '-2', ('-3/10', '9/10', '-4/5'), '7/10', '5/2'),     # timelike
    ('P3', '-3', ('1', '1', '1'), '-1/4', ('-1', '-1/2', '1/2'), '13/10', '2/5'),                 # timelike
    ('P4', '-1/5', ('0', '0', '0'), '-3/10', ('-1/20', '-1/50', '1/100'), '2', '1'),              # short timelike
    ('P5', '-13/10', ('0', '0', '0'), '-13/10', ('-1/5', '0', '-3/10'), '1/2', '3'),              # spacelike, equal time
    ('P6', '-1/20', ('0', '0', '0'), '-2/25', ('-3/2', '2', '-7/10'), '1', '1'),                  # spacelike, late times
)
