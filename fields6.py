# fields6.py -- LMFDB identification of the four sextic fields of the paper (Table 5): the fields of E_25^(6) and
# E_{4,12} (verify_sporadic_curves.m), of E_37 (verify_37.m) and of E_{2,24} (verify_sporadic_curves.m).  For each
# field we compute the PARI polredabs polynomial (the LMFDB normal form), the discriminant and the signature, look the
# polynomial up in nf_fields on the LMFDB mirror, and list all the sextic fields in the LMFDB with the same absolute
# discriminant.  Needs Sage, psycopg2 and network access.
# Run: python3 fields6.py > logs/fields6.log        Closing marker: FIELDS6_DONE
import psycopg2
from sage.all import pari, QQ, PolynomialRing, NumberField

R = PolynomialRing(QQ, "x"); x = R.gen()

def relative_quadratic(g, h):
    # the absolute field of L(z), where L = Q(a) with g(a) = 0 and z is a root of h(a, z)
    L = NumberField(g, "a"); a = L.gen()
    S = PolynomialRing(L, "z"); z = S.gen()
    return L.extension(h(a, z), "b").absolute_field("w").defining_polynomial().change_ring(QQ)

fields = [("E_25^(6)", relative_quadratic(x**3 - x**2 + 1, lambda a, z: z**2 + (a**2 - 2*a - 1)*z + a), "6.2.28037.1"),
          ("E_37", x**6 - 3150*x**5 + 796635*x**4 - 75770100*x**3 + 3111596775*x**2 - 44606598750*x - 85333003875,
           "6.6.300125.1"),
          ("E_{4,12}", relative_quadratic(x**3 - 3*x - 4, lambda a, z: z**2 + 1), "6.0.419904.2"),
          ("E_{2,24}", x**6 - 2*x**4 + 2*x**2 - 3, "6.2.231852.1")]
conn = psycopg2.connect(host="devmirror.lmfdb.xyz", dbname="lmfdb", user="lmfdb", password="lmfdb", connect_timeout=60)
cur = conn.cursor()
for name, f, paper_label in fields:
    pr = pari(f).polredabs()
    coeffs = [int(c) for c in pr.Vec()][::-1]          # constant term first, as in LMFDB
    D = int(pari(pr).nfdisc())
    r1, r2 = NumberField(R(str(pr)), "u").signature()
    cur.execute("select label from nf_fields where coeffs = %s::numeric[]", (coeffs,))
    rows = cur.fetchall()
    lab = rows[0][0] if rows else None
    cur.execute("select label from nf_fields where degree = 6 and disc_abs = %s order by label", (abs(D),))
    same = [r[0] for r in cur.fetchall()]
    print("FIELDLMFDB %s: polredabs %s ; disc %d ; signature (%d,%d) ; LMFDB %s ; sextic fields with |disc| %d: %s"
          % (name, pr, D, r1, r2, lab, abs(D), same))
    assert lab == paper_label
print("FIELDS6_DONE")
