# FENEB validation tutorials 2 (SN2) and 3 (Diels-Alder): compiled data

Source: `examples/validation/feneb_tutorials/tutorial_0{2,3}_*/feneb_run/`
(`output.log`, `feneb.restart`). Compiled by `compile_validation_tutorials.py`;
figure 7 by `figures/paper/scripts/paper_fig7_validation.py`.

## What the runs contain

- Only the force history per iteration (kJ mol^-1 A^-1, max RMS perpendicular
  force) and the final band (restart file) were kept. The per-iteration
  profiles were not stored (these runs predate `feneb_history.jsonl`), and the
  per-window samples in `data_collection/` are not labelled in the code by
  iteration or by ensemble, so the barriers cannot be recomputed here.
- Barriers quoted below are those written in the tutorials' READMEs. They are
  not reproduced by this compilation.

| Run | Iterations | Stored tolerance | Converged | Force first -> last | Reported barrier (kJ/mol) | Scan barrier (kJ/mol) |
|---|---|---|---|---|---|---|
| SN2 (1D, PM6, 15 images) | 5 | 0.010 | no | 6.33 -> 6.86 (flat for iterations 0-3) | 20.8 (README) | 37.0 |
| Diels-Alder (2D, PM6, 15 images) | 10 | 0.010 | no | 31.9 -> 49.1 (min 23.9 at it. 2) | 40.3 (README) | 96.0 |

## Points to check before using these numbers in the paper

1. Neither run converged, and the force grows for Diels-Alder. The reported
   barriers come from unconverged bands.
2. The SN2 force does not change over iterations 0-3 (6.3332 each time),
   which suggests the band did not move in those iterations. Not explained.
3. The final band in the restart file for Diels-Alder lies on a straight line
   from reactant to product (RC1 1.54 -> 3.77 A, RC2 1.54 -> 3.78 A), which
   is the initial linear interpolation. Whether the band moved at all is
   unclear from the restart alone.
4. The README's explanation for FENEB < scan (free energy vs potential energy,
   with entropy) is not quantified. For Diels-Alder, the README gives an
   initial band barrier of ~104 kJ/mol (PM6 energies, before any FENEB
   iteration). Reaching a 40 kJ/mol free energy would need a TS entropy contribution
   of T dS = 64 kJ/mol (dS about +213 J mol^-1 K^-1 at 300 K), which is
   implausible for this bimolecular reaction. The gap is more likely an
   artefact of the run than physics, but this has not been verified.

## Files

- `summary.csv`: one row per run (values above, plus the band range).
- `tutorial_02_sn2_force_history.csv`, `tutorial_03_diels_alder_force_history.csv`.
- `tutorial_02_sn2_final_band.csv`, `tutorial_03_diels_alder_final_band.csv`:
  restart band, RC values per image.

## Comentários sobre os problemas encontrados (em português)

**1. Nenhum dos dois runs convergiu.** O critério armazenado é 0,010 kJ mol⁻¹ Å⁻¹
e nunca foi atingido. Portanto, as barreiras de 20,8 e 40,3 kJ mol⁻¹ vêm de
bandas não convergidas e não podem ser usadas como validação no paper.

**2. Força do SN2 parada nas iterações 0 a 3.** O valor 6,3332 se repete
exatamente, o que indica que a banda não se moveu. Não encontrei a causa no código
nem no log. Hipótese a verificar: o passo do otimizador (FIRE) está zerado ou a
força de restrição não está chegando às imagens. Um teste com uma iteração e
impressão do deslocamento das imagens resolveria isso.

**3. Força crescente no Diels–Alder.** A força máxima sobe de 31,9 para 49,1
kJ mol⁻¹ Å⁻¹ ao longo das 10 iterações, o oposto do esperado para um run que
converge. Isso combina com o alerta do README sobre imagens próximas ao estado de
transição, que tornam a tangente instável. Precisa ser investigado antes de
qualquer uso dos números.

**4. Banda final é uma reta.** No `feneb.restart` do Diels–Alder, as imagens estão
sobre a interpolação linear inicial (RC1 de 1,54 a 3,77 Å, RC2 de 1,54 a 3,78 Å).
Não está claro se a banda se moveu. Pode ser que o restart salve as referências
fixas das janelas, e não as posições médias após o FENEB. Verificar antes de
afirmar qualquer deslocamento.

**5. Explicação entrópica não quantificada.** O README atribui a diferença
FENEB < varredura à energia livre. Para o Diels–Alder, a banda inicial já dá
~104 kJ mol⁻¹, e chegar a 40 kJ mol⁻¹ exigiria T·ΔS‡ ≈ 64 kJ mol⁻¹, ou seja,
ΔS‡ ≈ +213 J mol⁻¹ K⁻¹ a 300 K. Isso é implausível para uma reação bimolecular.
A hipótese mais provável é um problema do run, mas isso não foi verificado.

**6. Perfil por iteração não guardado.** Os runs são anteriores ao
`feneb_history.jsonl`, então a barreira por iteração não pode ser recalculada.
Os blocos de `data_collection/` não têm rótulo claro de iteração nem de ensemble,
e não foram usados para reconstruir perfis.

**Próximo passo sugerido:** refazer os dois runs com o `feneb_history.jsonl` ativo,
guardar o deslocamento das imagens a cada iteração e só então comparar com a
varredura.
