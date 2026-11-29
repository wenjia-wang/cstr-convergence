import pytest
from cstr_convergence import (
    XyloseModel, reaction_contributions, optimized_series, optimized_phi_series,
    optimized_psi_series, optimized_minimum_stages, williamson_metrics,
    williamson_phi, williamson_stage_requirement,
)
@pytest.mark.parametrize("c,terms,pre,post,peak,q42,q43",[
    (.033,(.2095,.1719,.1021,.0054),.0901,-.0847,.276,.141,.163),
    (.176,(.1433,.4733,.0561,-.0760),.1874,-.2634,.234,.471,.889),
    (.340,(.1060,.5895,.0352,-.1752),.1821,-.3574,.215,.650,1.857),
])
def test_si_reaction_decomposition(c,terms,pre,post,peak,q42,q43):
    m=XyloseModel()
    result=reaction_contributions(m,c)
    assert result.phi_terms == pytest.approx(terms,abs=1.5e-4)
    assert result.phi == pytest.approx(m.phi(c),abs=1e-7)
    assert result.phi4_pre == pytest.approx(pre,abs=1.5e-4)
    assert result.phi4_post == pytest.approx(post,abs=1.5e-4)
    assert result.peak_fraction == pytest.approx(peak,abs=.001)
    assert result.q42_out == pytest.approx(q42,abs=.001)
    assert result.q43_out == pytest.approx(q43,abs=.001)
    
@pytest.mark.parametrize("theta,phi,psi,counts",[
    (.001,.0239,.0310,(1,2,4)),(.01,.1082,.0554,(2,3,12)),
    (.1,.3273,-.0738,(4,7,33)),(.3,.4437,-.2115,(4,9,44)),
    (1.,.5,-.2917,(5,10,50)),(10.,.3273,-.0738,(4,7,33)),
    (100.,.1082,.0554,(2,3,12)),(1000.,.0239,.0310,(1,2,4)),
])
def test_si_consecutive(theta,phi,psi,counts):
    assert optimized_phi_series(1.,theta)==pytest.approx(phi,abs=6e-5)
    assert optimized_psi_series(1.,theta)==pytest.approx(psi,abs=6e-5)
    for p,n in zip((.90,.95,.99),counts):
        assert optimized_minimum_stages(1.,theta,p)==n
    for n in (1,2,5,10,20):
        a=optimized_series(1.,theta,n)[1]/optimized_series(1.,theta)[1]
        b=optimized_series(1.,1/theta,n)[1]/optimized_series(1.,1/theta)[1]
        assert a==pytest.approx(b,abs=1e-12)

@pytest.mark.parametrize("n,x",[(1,.6417),(2,.7253),(4,.7759),(10,.8094),(None,.8333)])
def test_si_williamson(n,x):
    result=williamson_metrics(n=n)
    assert result["conversion"]==pytest.approx(x,abs=6e-5)
    assert result["selectivity"]==pytest.approx(.97232,abs=2e-5)
    assert result["ratio"]==pytest.approx(35.121,abs=.02)

@pytest.mark.parametrize("objective,phi,counts",[
    ("conversion",.2986266,(3,6,30)),("yield_o",.2986266,(3,6,30)),
    ("selectivity",0.,(1,1,1)),
])
def test_si_williamson_objectives(objective,phi,counts):
    assert williamson_phi(objective=objective)==pytest.approx(phi,abs=1e-7)
    for p,n in zip((.90,.95,.99),counts):
        assert williamson_stage_requirement(objective=objective,retention=p)==n

@pytest.mark.parametrize("k1,k2,counts",[
    (.06,.002,(3,5,21)),(.5,.003,(2,3,9)),(2.33,.59,(4,9,43)),(3.88,3.42,(5,10,50)),
])
def test_si_benzyl(k1,k2,counts):
    from math import ceil,sqrt
    phi=optimized_phi_series(k1,k2)
    psi=optimized_psi_series(k1,k2)
    for p,n in zip((.90,.95,.99),counts):
        assert optimized_minimum_stages(k1,k2,p)==n
        assert ceil((phi+sqrt(phi*phi+4*(1-p)*psi))/(2*(1-p)))==n

def test_si_arrhenius_transcription():
    m=XyloseModel.from_arrhenius(433.15,.10)
    assert m.k_x_per_second==pytest.approx(2.5934e-4,rel=3e-5)
    assert m.alpha*m.k_x_per_second==pytest.approx(7.8410e-3,rel=3e-5)
    assert m.beta*m.k_x_per_second==pytest.approx(3.6459e-5,rel=3e-5)
    assert m.gamma_per_molar*m.k_x_per_second==pytest.approx(5.4569e-2,rel=3e-5)
    assert m.alpha==pytest.approx(30.2348,rel=3e-5)
    assert m.beta==pytest.approx(.14059,rel=3e-5)
    assert m.gamma_per_molar==pytest.approx(210.42,rel=3e-5)
