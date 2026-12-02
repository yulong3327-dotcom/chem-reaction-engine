"""独立溶解性基准（不读 knowledge.json），用于核对引擎溶解性数据。
返回 's' 可溶 / 'sl' 微溶 / 'i' 难溶 / None（该组合在水中不存在或不适用）。"""
ALK = {"Na+", "K+", "Cs+", "Rb+"}
ALWAYS_SOL_AN = {"NO3-", "CH3COO-", "HCOO-", "ClO3-", "MnO4-", "HCO3-", "HSO3-",
                 "H2PO4-", "HSO4-", "ClO-", "BrO-", "IO-", "C6H5COO-", "HS-"}
HYDRO_CATS = {"Al3+", "Fe3+", "Cr3+", "Sn4+"}          # 与弱酸根双水解，不存在
WEAK_AN = {"CO3^2-", "HCO3-", "SO3^2-", "HSO3-", "S2-", "HS-", "SiO3^2-", "ClO-",
           "[Al(OH)4]-", "AlO2-", "ZnO2^2-", "BeO2^2-", "BrO-", "IO-"}
OXO_METAL_AN = {"[Al(OH)4]-", "AlO2-", "ZnO2^2-", "BeO2^2-"}


def oracle(cat: str, an: str):
    if cat == "H+":
        return None
    if cat in HYDRO_CATS and an in WEAK_AN:
        return None
    if an in OXO_METAL_AN:
        return "s" if cat in ALK | {"Li+", "Ba2+"} else None
    if cat == "NH4+" and an in ("SiO3^2-", "OH-"):
        return None
    if cat in ALK or cat == "NH4+":
        return "s"
    if cat == "Li+":
        return {"F-": "sl", "CO3^2-": "sl", "PO4^3-": "i", "SiO3^2-": "i"}.get(an, "s")
    if an in ALWAYS_SOL_AN:
        if an in ("HCO3-", "HSO3-", "HS-") and cat not in {"Ca2+", "Ba2+", "Mg2+"}:
            return None                       # 过渡金属酸式弱酸盐不稳定
        if an == "HS-" and cat == "Mg2+":
            return None
        return "s"
    if an in ("Cl-", "Br-", "I-"):
        if cat == "Ag+":
            return "i"
        if cat == "Pb2+":
            return "i" if an == "I-" else "sl"
        if cat == "Hg2+":
            return {"Cl-": "s", "Br-": "sl", "I-": "i"}[an]
        return "s"
    if an == "F-":
        return {"Ca2+": "i", "Mg2+": "i", "Ba2+": "sl", "Pb2+": "i", "Fe3+": "sl",
                "Al3+": "sl", "Cr3+": "sl", "Sr2+": "i"}.get(cat, "s")
    if cat == "Sr2+":
        if an in ("S2-", "SO3^2-", "SiO3^2-", "HPO4^2-"):
            return None                    # 遇水水解，不以该盐形式存在
        return {"SO4^2-": "i", "CO3^2-": "i", "C2O4^2-": "i", "PO4^3-": "i",
                "OH-": "s", "F-": "i"}.get(an, "s")
    if an == "SO4^2-":
        return {"Ba2+": "i", "Pb2+": "i", "Ca2+": "sl", "Ag+": "sl", "Hg2+": None}.get(cat, "s")
    if an == "OH-":
        return {"Ba2+": "s", "Ca2+": "sl", "Ag+": None, "Hg2+": None}.get(cat, "i")
    if an == "S2-":
        if cat in ("Ca2+", "Ba2+", "Mg2+", "Be2+"):
            return None                       # 水中强烈水解
        return "i"
    if an == "SCN-":
        return "i" if cat in ("Ag+", "Hg2+") else "s"
    if an == "S2O3^2-":
        return {"Ag+": "i", "Ba2+": "sl", "Pb2+": "i", "Hg2+": None, "Cu2+": None,
                "Fe3+": None}.get(cat, "s")
    if an == "NO2-":
        return "sl" if cat == "Ag+" else "s"
    if an == "BrO3-":
        return {"Ag+": "sl", "Ba2+": "sl", "Pb2+": "sl"}.get(cat, "s")
    if an == "IO3-":
        return {"Ag+": "i", "Ba2+": "i", "Ca2+": "sl", "Pb2+": "i", "Hg2+": "i"}.get(cat, "s")
    if an == "Cr2O7^2-":
        return {"Ag+": "sl", "Pb2+": None, "Ba2+": None, "Hg2+": None}.get(cat, "s")
    if an == "MgCO3":
        return "sl"
    if an == "CO3^2-" and cat == "Mg2+":
        return "sl"
    if an in ("CO3^2-", "SO3^2-", "PO4^3-", "HPO4^2-", "SiO3^2-", "C2O4^2-"):
        return "i"
    return None


# 独立的酸强度基准（中学口径）：在水中完全电离的酸
STRONG_ACIDS = {"HCl", "HBr", "HI", "HNO3", "H2SO4", "HClO4", "HClO3", "HMnO4", "HBrO3", "HIO3"}
# 弱酸根 -> 结合 H+ 生成的弱酸/分解产物（不含 H2O、OH-）
WEAK_ACID_OF = {"F-": "HF", "CO3^2-": "CO2", "HCO3-": "CO2", "SO3^2-": "SO2", "HSO3-": "SO2",
                "S2-": "H2S", "HS-": "H2S", "ClO-": "HClO", "NO2-": "HNO2", "SiO3^2-": "H2SiO3",
                "PO4^3-": "H3PO4", "CH3COO-": "CH3COOH", "HCOO-": "HCOOH",
                "C6H5COO-": "C6H5COOH", "C2O4^2-": "H2C2O4", "BrO-": "HBrO", "IO-": "HIO",
                "S2O3^2-": "S"}
