import re
import nz_common as Z
T = open(Z.HERE + "/tablak.md", encoding="utf-8").read()


def sect(prefix, keep_x=None, col=1):
    m = re.search(r"^## " + re.escape(prefix) + r".*?(?=^## |^### |\Z)", T, re.S | re.M)
    txt = m.group(0).rstrip()
    if keep_x:
        out = []
        for ln in txt.split("\n"):
            if ln.startswith("| ") and not ln.startswith("| x") and not ln.startswith("| p"):
                c = ln.split("|")
                try:
                    if float(c[col]) not in keep_x:
                        continue
                except ValueError:
                    pass
            out.append(ln)
        txt = "\n".join(out)
    return txt.replace("## ", "#### ", 1)


MD = open(Z.HERE + "/nehezseg_sablon.md", encoding="utf-8").read()
MD = MD.replace("{{T1_6}}", sect("T1.6", {0.08, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.3}))
MD = MD.replace("{{T1_8}}", sect("T1.8", {0.08, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.3}))
MD = MD.replace("{{T3}}", sect("T3", {0.2, 0.4, 0.6, 0.8}, col=2))
MD = MD.replace("{{T4}}", sect("T4", {0.2, 0.4, 0.8, 1.3}, col=2))
MD = MD.replace("{{T6}}", sect("T6.", {0.08, 0.2, 0.4, 0.6, 1.0, 1.3}, col=2))
MD = MD.replace("{{T0}}", sect("T0"))
MD = MD.replace("{{T5b}}", sect("T5b"))
MD = MD.replace("{{T8}}", sect("T8"))
MD = MD.replace("{{T2}}", sect("T2"))
MD = MD.replace("{{T7}}", sect("T7"))
open(Z.HERE + "/nehezseg.md", "w", encoding="utf-8").write(MD)
print("ok")
