"""Vérifie que les artefacts régénérés disent la même chose que ceux du dépôt.

À lancer après les générateurs (c'est ce que fait l'intégration continue) :

    py tools/make_figures.py
    py tools/make_offline_data.py
    py fem_ballast_beton.py
    py tools/verifier_derive.py

Une comparaison octet par octet échoue d'une machine à l'autre sans que rien
n'ait changé : dernières décimales des flottants, lissage des polices, date de
création inscrite dans les PDF. On compare donc le contenu : les nombres à une
tolérance près, les images par leurs pixels. Tout autre fichier modifié par un
générateur est une erreur.
"""
import io
import json
import os
import subprocess
import sys

import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOLERANCE = 1e-6          # relative, et absolue pour les valeurs proches de zéro
# Écart moyen par pixel, sur une échelle de 0 à 1.
TOLERANCE_IMAGE = 0.004
DEBUT, FIN = "const OFFLINE = ", ";\n"


def git(*args):
    return subprocess.run(["git", *args], cwd=RACINE, check=True, capture_output=True).stdout


def meme_contenu(a, b):
    """Égalité de deux structures JSON, à la tolérance près sur les nombres."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(meme_contenu(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(meme_contenu, a, b))
    nombres = (int, float)
    if isinstance(a, nombres) and isinstance(b, nombres):
        return bool(np.isclose(a, b, rtol=TOLERANCE, atol=TOLERANCE))
    return a == b


def comparer_page(avant, apres):
    def decoupe(octets):
        page = octets.decode("utf-8").replace("\r\n", "\n")
        i = page.index(DEBUT) + len(DEBUT)
        j = page.index(FIN, i)
        return page[:i] + page[j:], json.loads(page[i:j])

    (reste_a, donnees_a), (reste_b, donnees_b) = decoupe(avant), decoupe(apres)
    if reste_a != reste_b:
        return "le générateur a modifié autre chose que le jeu hors-ligne"
    return None if meme_contenu(donnees_a, donnees_b) else "le jeu hors-ligne a changé"


def comparer_csv(avant, apres):
    def lire(octets):
        texte = octets.decode("utf-8")
        return texte.splitlines()[0], np.loadtxt(io.StringIO(texte), delimiter=",", skiprows=1)

    (entete_a, a), (entete_b, b) = lire(avant), lire(apres)
    if entete_a != entete_b or a.shape != b.shape:
        return "le format a changé"
    if not np.allclose(a, b, rtol=TOLERANCE, atol=TOLERANCE):
        return f"les valeurs ont changé (écart max {np.abs(a - b).max():.3g})"
    return None


def comparer_png(avant, apres):
    from matplotlib.image import imread

    a, b = (imread(io.BytesIO(o), format="png")[..., :3] for o in (avant, apres))
    if a.shape != b.shape:
        return f"les dimensions ont changé : {a.shape} → {b.shape}"
    ecart = float(np.abs(a - b).mean())
    return f"l'image a changé (écart moyen {ecart:.4f})" if ecart > TOLERANCE_IMAGE else None


def comparer_pdf(avant, apres):
    """Le PDF est la même figure que le PNG de même nom, contrôlé par ailleurs."""
    return None


COMPARATEURS = {".html": comparer_page, ".csv": comparer_csv,
                ".png": comparer_png, ".pdf": comparer_pdf}


def main():
    derives = []
    for nom in git("diff", "--name-only", "-z").decode("utf-8").split("\0"):
        if not nom:
            continue
        comparer = COMPARATEURS.get(os.path.splitext(nom)[1])
        chemin = os.path.join(RACINE, nom)
        if comparer is None or not os.path.exists(chemin):
            probleme = "fichier modifié ou supprimé de façon inattendue"
        else:
            with open(chemin, "rb") as f:
                probleme = comparer(git("show", f"HEAD:{nom}"), f.read())
        print(f"{'DÉRIVE' if probleme else 'ok    '}  {nom}{' : ' + probleme if probleme else ''}")
        if probleme:
            derives.append(f"{nom} : {probleme}")

    if derives:
        print("::error::" + " | ".join(derives)
              + " — relance les générateurs et commite le résultat")
        return 1
    print("Les artefacts du dépôt correspondent au solveur.")
    return 0


if __name__ == "__main__":
    for flux in (sys.stdout, sys.stderr):
        flux.reconfigure(encoding="utf-8")
    sys.exit(main())
