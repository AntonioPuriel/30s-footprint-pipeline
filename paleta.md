# Paleta de colores (estética personal)

Verde oliva con acento óxido, sobre fondos claros algo verdosos.
Fuente: variables CSS de `index.html` del portfolio (`AntonioPuriel.github.io`); el material de apoyo del IBPC usa la misma.

## Modo claro

| Variable | Hex | Uso |
|---|---|---|
| `--bg` | `#f3f5ef` | Fondo (blanco roto verdoso) |
| `--surface` | `#ffffff` | Tarjetas y paneles |
| `--fg` | `#1d2419` | Texto principal |
| `--muted` | `#5d6757` | Texto secundario |
| `--line` | `#d8ddcd` | Bordes y separadores |
| `--accent` | `#5b6e2c` | Acento principal (verde oliva) |
| `--accent-soft` | `#e6ebd6` | Fondo de resaltados en oliva |
| `--rust` | `#a3552f` | Segundo acento (óxido / terracota) |
| `--rust-soft` | `#f6e6dc` | Fondo de resaltados en óxido |

## Modo oscuro

| Variable | Hex |
|---|---|
| `--bg` | `#141812` |
| `--surface` | `#1c2119` |
| `--fg` | `#e8ecdf` |
| `--muted` | `#9aa58f` |
| `--line` | `#323b2b` |
| `--accent` | `#b5c97a` |
| `--accent-soft` | `#2a3320` |
| `--rust` | `#e09068` |
| `--rust-soft` | `#3a271d` |

## Colores sueltos

- `--disc: #e3e8d9` (portfolio)
- `--lab: #7a7f86` (claro) / `#a3a9b0` (oscuro): gris neutro (material de apoyo)

## Tipografía

- **Literata**: títulos y texto serif.
- **IBM Plex Sans**: interfaz.
- Fuentes autoalojadas en `assets/fonts/` del repo del portfolio (SIL OFL 1.1).

## CSS listo para copiar

```css
:root{--bg:#f3f5ef;--surface:#ffffff;--fg:#1d2419;--muted:#5d6757;--line:#d8ddcd;--accent:#5b6e2c;--accent-soft:#e6ebd6;--rust:#a3552f;--rust-soft:#f6e6dc}
@media (prefers-color-scheme:dark){:root{--bg:#141812;--surface:#1c2119;--fg:#e8ecdf;--muted:#9aa58f;--line:#323b2b;--accent:#b5c97a;--accent-soft:#2a3320;--rust:#e09068;--rust-soft:#3a271d}}
```
