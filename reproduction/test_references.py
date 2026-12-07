"""Regression checks for native equation labels, constants and release structure."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SOURCE = (ROOT / "manuscript.tex").read_text()

class NativeReferences(unittest.TestCase):
    def test_literal_mathematics_in_main_source(self):
        start = SOURCE.index(r"\section{9.") if r"\section{9." in SOURCE else SOURCE.index(r"\section{The midpoint across binary")
        stop = SOURCE.index(r"\section{The rare-source cost}", start)
        midpoint = SOURCE[start:stop]
        for literal, count in {
            "r(1)": 1, "M(1)": 1, "R(5)": 2, "R(1)": 2,
            "U(5)": 3, "V(5)": 4, "F(1)": 1, "F(5)": 1,
            "13^{13}": 1, "16\\cdot 5^5": 1,
        }.items():
            self.assertEqual(midpoint.count(literal), count, literal)
        self.assertIn(r"v(L+s)=L+O(1)", SOURCE)
        self.assertIn(r"\sigma L(1+o(1))", SOURCE)
        self.assertNotRegex(SOURCE, r"[A-Za-z]\((?:9|D)\.[0-9]+\)")

    def test_public_structure_and_dependencies(self):
        self.assertIn(r"\documentclass[11pt,reqno]{amsart}", SOURCE)
        self.assertNotIn(r"\tableofcontents", SOURCE)
        self.assertNotIn(r"\tag{", SOURCE)
        self.assertEqual(SOURCE.count(r"\begin{theorem}"), 6)
        disclosure = "Artificial intelligence tools were used throughout the research, verification, and preparation of this manuscript."
        self.assertEqual(SOURCE.count(disclosure), 1)
        labels = re.findall(r"\\label\{([^}]+)\}", SOURCE)
        self.assertEqual(len(labels), len(set(labels)))
        for ref in re.findall(r"\\(?:eqref|ref)\{([^}]+)\}", SOURCE):
            self.assertIn(ref, labels)
        bibitems = re.findall(r"\\bibitem\{([^}]+)\}", SOURCE)
        for group in re.findall(r"\\cite\{([^}]+)\}", SOURCE):
            self.assertTrue(set(group.split(",")).issubset(bibitems))
        for figure in re.findall(r"\\includegraphics\[[^]]+\]\{([^}]+)\}", SOURCE):
            self.assertTrue((ROOT / figure).is_file(), figure)

    def test_numbering_follows_insertions(self):
        template = r"""
\documentclass{amsart}
\usepackage{amsmath}
\begin{document}
INSERT
\begin{equation}\label{eq:test} f(5)=O(1)+o(1)+r(1)+M(1)+2\end{equation}
Equation \eqref{eq:test}.
\end{document}
"""
        with tempfile.TemporaryDirectory(prefix="ingleton-reference-test-") as tmp:
            p=Path(tmp)
            for insertion, number in (("", "1"), (r"\begin{equation} x=0 \end{equation}", "2")):
                source=template.replace("INSERT",insertion)
                self.assertIn("f(5)=O(1)+o(1)+r(1)+M(1)+2",source)
                (p/"test.tex").write_text(source)
                for _ in range(2):
                    subprocess.run(["pdflatex","-halt-on-error","-interaction=nonstopmode","test.tex"],
                                   cwd=p,check=True,stdout=subprocess.DEVNULL)
                aux=(p/"test.aux").read_text()
                self.assertIn(r"\newlabel{eq:test}{{"+number+"}", aux)

if __name__ == "__main__":
    unittest.main(verbosity=2)
