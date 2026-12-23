"""Le solveur embarqué dans la page doit rendre les mêmes nombres que Python.

La page calcule dans le navigateur pour réagir en direct aux curseurs : la même
physique est donc écrite deux fois. Ces tests extraient `coeurFEM` de
`fem_visualizer.html`, l'exécutent avec Node et comparent chaque résultat à
celui du solveur de référence.

    py -m pytest test_solveur_navigateur.py -v
"""
import io
import json
import os
import shutil
import subprocess

import numpy as np
import pytest

import app as A
import materials as MAT

RACINE = os.path.dirname(os.path.abspath(__file__))
NODE = shutil.which("node")

# Sans Node la comparaison est impossible ; en intégration continue, son absence
# doit se voir au lieu de désactiver la suite en silence.
pytestmark = pytest.mark.skipif(NODE is None and not os.environ.get("CI"),
                                reason="Node.js n'est pas installé")

LANCEUR = """
const entree = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const coeur = new Function(entree.source + '; return coeurFEM();')();
console.log(JSON.stringify(entree.appels.map(([type, args]) => {
  try { return coeur[type](args); } catch (e) { return { code: e.code || String(e) }; }
})));
"""


def navigateur(*appels):
    page = io.open(os.path.join(RACINE, "fem_visualizer.html"), encoding="utf-8").read()
    source = page[page.index("// <coeur-fem>"):page.index("// </coeur-fem>")]
    r = subprocess.run([NODE, "-e", LANCEUR], capture_output=True, encoding="utf-8", timeout=60,
                       input=json.dumps({"source": source, "appels": appels}))
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout)


def proches(js, py, rel=1e-5, absolu=2e-3):
    assert np.allclose(np.array(js, float), np.array(py, float), rtol=rel, atol=absolu)


CAS = [
    {},
    {"p": 800, "E_b": 50},
    {"p": 50, "E_b": 300, "delta_T": -10},
    {"delta_T": 80, "alpha_b": 3e-5, "alpha_c": 2e-5},
    {"delta_T": 0, "p": 550},
    {"span": 0.05, "lx": 1.6, "ly": 0.15},
    {"span": 0.60, "lx": 1.0, "ly": 0.80, "E_c": 5000},
    {"nx": 48, "ny": 21, "p": 425},
]


@pytest.mark.parametrize("cas", CAS, ids=lambda c: "-".join(f"{k}{v}" for k, v in c.items()) or "defaut")
def test_simulation_identique(cas):
    p = A.parse_params(dict({"nx": 16, "ny": 7} if cas else {}, **cas))
    py = A.run_simulation(p)
    js, = navigateur(["simulation", p])
    assert js["mesh"] == py["mesh"]
    for cle in ("x_cm", "uy_ballast", "uy_beton"):
        proches(js[cle], py[cle])
    for cle, valeurs in py["fields"].items():
        proches(js["fields"][cle], valeurs)
    for cle, valeur in py["summary"].items():
        if cle != "solve_ms" and not cle.startswith("iterations"):
            assert js["summary"][cle] == pytest.approx(valeur, rel=1e-5, abs=1e-6), cle


def test_materiaux_et_profils_identiques():
    client = A.app.test_client()
    fiches = {m["id"]: m for m in client.get("/api/materials").get_json()["materials"]}
    geo = {"nx": 16, "ny": 7}
    p = A.parse_params(geo)
    # le ballast consolidé n'a pas de solution isolément : voir le test suivant
    ids = [i for i in MAT.MATERIALS if i != "ballast_consolide"]
    profils = [[["ballast", 70], ["grave_bitume", 30]],
               [["ballast", 40], ["grave_non_traitee", 30], ["sol_support", 30]]]

    js_mat, js_prof = navigateur(
        ["empilements", {"params": p, "piles": [[[fiches[i], 1]] for i in ids]}],
        ["empilements", {"params": p, "piles": [[[fiches[i], e] for i, e in q] for q in profils]}])
    py_mat = [s for lot in (ids[:4], ids[4:]) for s in client.post(
        "/api/compare-materials", json=dict(geo, materials=lot)).get_json()["series"]]
    py_prof = client.post("/api/profile", json=dict(geo, profiles=[
        {"layers": [{"id": i, "epaisseur": e} for i, e in q]} for q in profils])).get_json()["series"]

    for js, py in zip(js_mat["series"] + js_prof["series"], py_mat + py_prof, strict=True):
        proches(js["uy"], py["uy"])
        for cle in ("bowl", "evp_max_pct", "vm_max_kpa"):
            assert js[cle] == pytest.approx(py[cle], rel=1e-5, abs=1e-6), cle


@pytest.mark.parametrize("cas", [
    {},
    {"f_left_kn": 100, "f_right_kn": 0, "gauge": 1.0},
    {"longueur": 10, "k_ballast_MPa": 300, "ei_MNm2": 0.5, "k_dff_kn_mm": 400},
])
def test_birail_identique(cas):
    p = A.parse_rail(cas)
    py = A.app.test_client().post("/api/twin-rail", json=p).get_json()
    js, = navigateur(["birail", p])
    assert set(js) == set(py) and set(js["summary"]) == set(py["summary"])
    for cle, valeur in py.items():
        if isinstance(valeur, list):
            proches(js[cle], valeur)
    for cle, valeur in py["summary"].items():
        assert js["summary"][cle] == pytest.approx(valeur, rel=1e-5, abs=2e-3), cle


def test_les_deux_solveurs_refusent_les_memes_cas():
    p = A.parse_params({"nx": 16, "ny": 7, "p": 50, "E_b": 500, "delta_T": -20})
    with pytest.raises(A.SolverDivergence):
        A.run_simulation(p)

    q = A.parse_params({"nx": 16, "ny": 7})
    corps = {"nx": 16, "ny": 7, "materials": ["ballast_consolide"]}
    assert A.app.test_client().post("/api/compare-materials", json=corps).status_code == 422

    fiches = {m["id"]: m for m in MAT.catalogue()}
    simu, comparaison = navigateur(
        ["simulation", p],
        ["empilements", {"params": q, "piles": [[[fiches["ballast_consolide"], 1]],
                                                [[fiches["beton"], 1]]]}])
    assert simu == {"code": "divergence"}
    # un matériau sans solution n'empêche pas d'obtenir les autres
    assert comparaison["series"][0] == {"erreur": "divergence"}
    assert comparaison["series"][1]["bowl"] > 0


def test_erreurs_explicites():
    p = A.parse_params({"nx": 16, "ny": 7})
    beton = next(m for m in MAT.catalogue() if m["id"] == "beton")
    codes = [r.get("code") for r in navigateur(
        ["simulation", dict(p, span=0.6, lx=0.4)],
        ["birail", dict(A.parse_rail({}), f_left_kn=0, f_right_kn=0)])]
    assert codes == ["semelle_large", "charge_nulle"]

    mince, = navigateur(["empilements", {"params": p, "piles": [[[beton, 95], [beton, 5]]]}])
    assert mince["series"] == [{"erreur": "couche_mince"}]
