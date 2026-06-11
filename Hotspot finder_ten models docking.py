from pymol import cmd

def _hex_to_rgb01(hexstr):
    h = hexstr.strip().lstrip("#")
    return [int(h[0:2],16)/255.0, int(h[2:4],16)/255.0, int(h[4:6],16)/255.0]

def hotspot_pink_with_red_overlay(protein="model_1_0001", ligand_prefix="lig_", cutoff=4.0,
                                  min_frac=0.20, top_n=None,
                                  base_color="white", base_alpha=0.65,
                                  contact_alpha=0.35, hotspot_alpha=0.15):
    """
    Colorea contactos y hotspots con la paleta:
      - Contactos (freq > 0): rosado F2BAC9
      - Hotspots (freq alta): rojo DE3C4B superpuesto
    Hotspots se definen por:
      - min_frac: frecuencia mínima (0..1) respecto al total de ligandos, y/o
      - top_n: resi con mayor frecuencia (si no es None)
    """
    cutoff = float(cutoff)
    min_frac = float(min_frac)

    # 1) detectar ligandos cargados
    loaded = cmd.get_object_list()
    ligs = [o for o in loaded if o.startswith(ligand_prefix)]
    if not ligs:
        print(f"⚠️ No hay ligandos con prefijo '{ligand_prefix}'. Objetos: {loaded}")
        return
    n_lig = len(ligs)

    # 2) contar frecuencia por residuo
    freq = {}  # (chain,resi) -> count
    for lig in ligs:
        m = cmd.get_model(f"(byres ({protein} within {cutoff} of {lig})) and polymer.protein")
        for a in {(x.chain, x.resi) for x in m.atom}:
            freq[a] = freq.get(a, 0) + 1
    if not freq:
        print("⚠️ No hubo contactos para ese cutoff.")
        return

    # 3) construir selecciones: todos los contactos y los hotspots
    contact_terms = []
    for (ch, ri), c in freq.items():
        contact_terms.append(f"({protein} and chain {ch} and resi {ri})")

    # criterio de hotspot
    # a) por umbral de fracción
    frac_thr = min_frac * n_lig
    hot_items = [(k, v) for k, v in freq.items() if v >= frac_thr]
    # b) por top_n (si se pide)
    if top_n:
        top_n = int(top_n)
        hot_sorted = sorted(freq.items(), key=lambda kv: kv[1], reverse=True)[:top_n]
        hot_set = {k for k, _ in hot_items} | {k for k, _ in hot_sorted}
        hot_items = [(k, freq[k]) for k in hot_set]

    hotspot_terms = [f"({protein} and chain {ch} and resi {ri})" for (ch, ri), _ in hot_items]

    # crear selecciones
    cmd.select("contacts_sel", " or ".join(contact_terms) if contact_terms else "none")
    cmd.select("hotspots_sel", " or ".join(hotspot_terms) if hotspot_terms else "none")

    # 4) definir colores de la paleta
    cmd.set_color("pal_pink", _hex_to_rgb01("F2BAC9"))  # rosado suave para TODOS los contactos
    cmd.set_color("pal_red",  _hex_to_rgb01("DE3C4B"))  # rojo para HOTSPOTS

    # 5) pintar: fondo neutro + contactos rosados + hotspots rojos encima
    cmd.show("surface", protein)
    cmd.color(base_color, protein)
    cmd.set("transparency", base_alpha, protein)

    if cmd.count_atoms("contacts_sel") > 0:
        cmd.color("pal_pink", "contacts_sel")
        cmd.set("transparency", contact_alpha, "contacts_sel")

    if cmd.count_atoms("hotspots_sel") > 0:
        cmd.color("pal_red", "hotspots_sel")
        cmd.set("transparency", hotspot_alpha, "hotspots_sel")

    # opcional: mostrar ligandos como sticks tenues
    for lig in ligs:
        cmd.show("sticks", lig)
        cmd.set("stick_transparency", 0.5, lig)

    cmd.orient(protein)
    print(f"✅ Contactos en rosado (F2BAC9) y hotspots en rojo (DE3C4B). "
          f"min_frac={min_frac:.2f} (>= {int(frac_thr)}/{n_lig}), top_n={top_n}")

# registra el comando
cmd.extend("hotspot_pink_with_red_overlay", hotspot_pink_with_red_overlay)
