# Pipeline de montagem de sistemas no DYFF-1.0eh

*Resumo dos princípios adotados na preparação de sistemas DYFF-1.0eh (Seminário modificado, cargas CM5, solvente implícito, biblioteca de resíduos). 2026-11-16.*

## 1. Visão geral (dado bruto → sistema pronto)

```
PDB / MOL2 / coordenadas
  → percepção de ligações (quando não há bonds no arquivo)
  → Prepare DYFF System (hidrogênios, protonação, sítios metálicos)
  → biblioteca de resíduos (match por isomorfismo de grafo)
  → átomos fora da biblioteca → xTB (CM5 + Seminário + torções)
  → DefineMMModel (DYFF + edits por termo)
```

- **Percepção de ligação:** `pdynamo.bond_order_perception` (Wang & Case) para PDB sem conectividade; MOL2 já traz ordens de ligação (`mol2_import.py`, com fallback via obabel quando a leitura nativa falha).
- **Prepare DYFF System** (`dyff_prep.py`): constrói hidrogênios, decide estado de protonação, detecta sítios metálicos por distância (soma dos raios covalentes + 0.5 Å), remove capas covalentes (ACE/NH2), completa resíduos truncados.
- **Biblioteca de resíduos** (`residue_library.py`): compara cada resíduo contra ~26 templates por isomorfismo de grafo. Resíduo que bate = usa parâmetros **pré-computados por DFT** (cargas CM5, bonds/angles de Seminário, torções). Isso cobre os 20 aminoácidos padrão e variantes comuns — é o caminho barato e validado.
- **Átomos fora da biblioteca** (`rest_atoms`): ligantes, cofatores, resíduos não-padrão, sítios metálicos, Cys em dissulfeto. Esses vão para xTB sob demanda, em subsistemas capeados com H (`subsystem.py`), processados em paralelo por grupo conectado.

## 2. Princípio de base do DYFF

DYFF não tem arquivo de parâmetros — é "UFF-like": tipo de átomo vem só de **elemento + hibridização + ordem de ligação**, e os termos (bond/angle/dihedral/out-of-plane) são gerados por **regras geométricas genéricas**. O que fazemos é **corrigir esses termos genéricos** com dados de química quântica, termo a termo, guardando os valores como *edits* por par/trio de átomos (`dyff_edits.py`, `MMModelDYFFEdited`) em vez de reescrever o campo de força inteiro. Cada edit é amarrado a uma "assinatura de topologia" — se a conectividade local mudar, o edit é descartado em vez de aplicado errado.

## 3. Cargas parciais — CM5

- **Padrão:** CM5 (Charge Model 5) sobre **GFN1-xTB**, com **solvente implícito ALPB (água)** por padrão (`solvent="water"` em `rest_charges`/`xtb_cm5`). É o mesmo esquema usado na biblioteca de resíduos (validado contra PDBCharges, MAE 0.010 e em 1ALF).
- **Alternativa para ligantes carregados:** RESP sobre GFN2-xTB ou HF/6-31G* (`ligand_charges="resp-xtb"/"resp-hf"`), escolhido quando CM5 não é suficiente (zwitteríons, grupos muito polarizados).
- **Escala opcional:** `cm5_scale` reescala dentro de cada grupo/resíduo mantendo o total (`q' = q_mean + s(q - q_mean)`); testado em dipeptídeos SPICE (gas-phase, 0.7–0.8 ótimo), **não validado em fase condensada** — por isso o padrão é 1.0 e só mexemos nisso quando testado.

## 4. Bonds e angles — Seminário modificado

- Vêm do **Hessiano de xTB** (`seminario.py`), não de tabelas: para cada par/trio de átomos "fora da biblioteca", o bloco da matriz Hessiana projetado na direção da ligação/ângulo vira constante de força (método de Seminário modificado, Allen et al. 2018 — o mesmo princípio do MCPB.py do AMBER para metais).
- Métodos disponíveis: **GFN2-xTB** (padrão, aceita solvente implícito) ou **g-xTB** (mais caro, mais preciso, só fase gasosa — tblite não tem solvente implícito). Disponível tanto no "Prepare DYFF System" quanto no refinamento via janela DYFF Parameters.
- **Guard-rails:** `MIN_BOND_K`/`MIN_ANGLE_K` — constante não-física (ex.: carboxilato em fase gasosa dá k negativo) faz o termo manter o valor padrão do DYFF em vez do valor do xTB; fica registrado em `skipped`.
- **Calibração opcional:** quando existe biblioteca de Hessianos DFT por ambiente químico (`bond_library.py`), os valores de xTB são corrigidos (`shift`, `ratio`) antes do guard-rail.
- **Correção de 2026-11-16 (parte 1 — âncoras):** o subsistema capeado roda `xtb --ohess` (otimiza geometria **e depois** tira o Hessiano). Sem nada fixo, um sítio multidentado (metal com 4 doadores) relaxa livremente no vácuo e perde a geometria real da proteína. Fixamos só os átomos de fronteira (ligados a uma capa de H). Essa parte é real e reproduzível, mas **não bastou**: o sítio continuou distorcendo depois da otimização do sistema completo.
- **Correção de 2026-11-16 (parte 2 — ângulo doador-metal-doador é descartado do ajuste):** o DYFF já tem um mecanismo próprio para o ângulo doador-M-doador (geometria ideal percebida da estrutura + constante de força estilo UFF pelas cargas efetivas, calibrado contra tmQM — `dyff_edits.py`'s `_preset_metal_geometry`/`_metal_angles`). Um edit por termo do Hessian para o MESMO trio sobrepõe esse mecanismo, e o ajuste do Hessian do fragmento capeado é consistentemente mole demais para esse ângulo específico quando o resto da proteína volta a entrar em jogo (1ZNF: k ajustado ~95-150 kJ/mol/rad², sítio caiu para 80-134° depois de otimizar o sistema completo, em 3 execuções independentes). Agora `seminario.drop_metal_centered_angles` descarta esse edit (mantém ligação e os ângulos centrados no doador, ex. Cys CB-SG-Zn, que não competem com nada). Revalidado pelo pipeline real (1ZNF): 113.8°/105.1° (Cys-Zn-Cys/His-Zn-His) depois de otimizar, idêntico ao cristal. Ver `fraglib/reports/fraglib_status.md` seção 17 e 17.1.

## 5. Sítios metálicos

- Detectados por distância, não por nome de resíduo. Dois modelos:
  - **bonded**: ligações explícitas metal–doador, tipado via `MMModelDYFFEdited.typeOverrides`, refinado com o Hessiano (Seminário) junto dos resíduos doadores.
  - **ionic**: íon livre (sem ligação explícita) quando doadores insuficientes — mais simples, mas perde ligantes fracos (ex.: Met axial em plastocianina tipo 1).
- 19 metais têm estado de oxidação/multiplicidade/raio padrão (`METALS`, +Ru/Pd desde 2026-11-18); metal fora dessa lista agora é **sinalizado** (`unrecognized_metals`) em vez de virar íon silencioso sem aviso.
- **Correção de 2026-11-17 (`METALS_BY_CODE`):** o código HETATM do PDB às vezes já declara um estado de oxidação específico diferente do default genérico do elemento (`CU1`=Cu(I) vs. `CU`=Cu(II) genérico; `FE2`=Fe(II) vs. `FE`=Fe(III) genérico). Antes da correção, `analyze()` olhava só o número atômico e ignorava essa informação — confirmado em escala (n=20 estruturas reais, 100% de erro) na checagem em massa do `metal_reference_db` (ver `DYFF_validation/protocols/metal_reference_db_bulk_crosscheck.md`). Agora o código específico (`CU1`, `CU3`, `FE2`, `MN3`, `3CO` — valores confirmados contra o Chemical Component Dictionary do PDB) tem prioridade sobre o default genérico; códigos genéricos (`ZN`, `CU`, `FE`, ...) continuam exatamente como antes.
- **Correção de 2026-11-18 (contato fraco + arbitragem multi-metal):** um doador detectado por distância nem sempre é uma ligação real — um contato adventício/de cristalização (9PWM: 2 doadores de Mn a 2,42/2,51 Å, já 18-20% além da soma dos raios covalentes) era tratado como ligação forte igual a qualquer outra, e o otimizador comprimia por 0,74-0,77 Å. `WEAK_CONTACT_FACTOR` (1,15×) exclui esse doador da contagem "bondable" e da ligação forte — **mas só quando o elemento tem 4+ sítios na estrutura** (`MANY_SAME_ELEMENT_SITES`): validado contra `metal_reference_db`, um limiar só-por-distância quebraria a ligação real Ni–His de 2KAU (urease, 2,31 Å, mesma faixa de razão que o contato fraco do 9PWM) — a contagem de sítios do mesmo elemento é o sinal que separa "adventício" (muitos sítios redundantes) de "cofator genuíno" (poucos, o normal biológico). Um limiar rígido (`HARD_WEAK_CONTACT_FACTOR`, 1,30×) ainda pega contatos inequivocamente longos independente de redundância. Separadamente, quando dois sítios metálicos disputam o mesmo átomo doador (1XMK: dois Cd²⁺ adjacentes e um Cys-S comum — a ligação quebrava, 2,61→4,10 Å), a ligação forte agora fica só com o metal mais próximo (`_arbitrate_shared_donors`).
- **Adição de 2026-11-18 (busca por assinatura de coordenação):** segunda camada de prioridade entre `METALS_BY_CODE` e o default genérico — carga/multiplicidade por padrão local de doadores (elemento + conjunto de elementos doadores, ex. `"Fe:O"` → Fe(II) alto-spin de um hexaaquo), gerada a partir das 45 entradas individualmente verificadas do `metal_reference_db` (`pdynamo/data/metal_coordination_signatures.json`, script `DYFF_validation/scripts/build_metal_coordination_signatures.py`). Funciona também para estruturas isoladas sem nenhum código PDB (um `.xyz` puro), ao contrário do `METALS_BY_CODE`.
- **Adição de 2026-11-18 (`dyff_prep.hapto_sites()`, visibilidade de hapticidade):** um ligante η (ex. ciclopentadienil do ferroceno) já tem tratamento especial — `dyff_edits.HAPTO_BOND_OFFSETS`, calibrado em 2026-10-13 contra complexos η do tmQM, roda dentro de `MMModelDYFFEdited._preset_metal_geometry()` e já estava sendo aplicado corretamente (confirmado por instrumentação: os 10 pares Fe–C do ferroceno são identificados em `model._hapto_bonds`). O que faltava era visibilidade: `dyff_prep` nunca sinalizava ao usuário/script que um sítio era η-coordenado, então olhava igual a um sítio clássico corretamente modelado no relatório de preparação. `hapto_sites()` reexecuta a mesma classificação (`pdynamo.metal_geometry.perceive_system`) e preenche `report["hapto_sites"]` + um aviso explícito. Achado residual, não corrigido: mesmo com o offset ativo, o ferroceno otimizado ainda desvia +0,18 Å (2,054→2,238 Å) do valor de entrada/literatura — o offset genérico por elemento (`HAPTO_BOND_OFFSETS[26]=+0,247 Å`) parece grande demais para este par Fe–Cp específico; recalibrar precisaria reavaliar todo o conjunto de treino do tmQM, não feito aqui.

## 6. Torções

- Preferência por **biblioteca DFT** (QCArchive TorsionDrive, B3LYP-D3BJ/DZVP), buscada por ambiente químico (exato → 2 ligações → 1 ligação ao redor da ligação) — tão bom quanto ou melhor que escanear a própria molécula.
- Ligação flexível sem cobertura na biblioteca: **scan relaxado em xTB** (24 pontos) + ajuste de série de cosseno.
- Torção só é usada **junto** com bonds/angles de Seminário — a biblioteca foi validada em cima dessa base, não isolada.
- **Correção de 2026-11-08 (χ1 de cadeia lateral, biblioteca de resíduos):** o termo de torção force-matched do vínculo χ1 (CA–CB) de cada resíduo, ajustado por um fit genérico de 4 termos cosseno, saiu mal condicionado para a maioria dos aminoácidos (mínimos espúrios em 0° ou ±49°/±130° em vez de ±60°/180°) — confirmado virar rotâmero errado em proteínas reais (ASP 95%, ILE 71% fora de 30° do cristal). `residue_library.chi1_bond_refs()`/`library_edits()` descartam esse termo específico, caindo na regra genérica do DYFF só para esse vínculo (bonds/ângulos/φ/ψ/ω/χ2+ inalterados) — 15,8%→9,9% fora de 30° no agregado (stock = 7,5%).
- **Correção de 2026-11-18 (χ1, descarte seletivo):** o descarte global do item acima piorava SER e LYS (o termo "quebrado" acidentalmente protegia esses dois). `CHI1_KEEP_RESIDUES = {"SER","NSER","CSER","LYS","NLYS","CLYS"}` mantém o termo original só para esses — agregado 10,1%→8,0% nas 7 proteínas de metal, sem reverter ASP/ILE. THR foi testado e excluído: seu próprio termo é tão malformado quanto o de ASP/ILE (mesmo colapso de mínimo), então mantê-lo não ajuda. Descartado como causa: a suavização de LJ dos hidrogênios polares (OG-H/OG1-H/NZ-H) — isolada, dá o mesmo resultado que o descarte global, não é o fator. Ver `DYFF_validation/LAB_NOTEBOOK.md` 2026-11-18 e `dyff_validation_Nov_17_2026/03_metals_tmqm_metalloproteins/report.html` seção 8.

## 7. Out-of-plane / impropers

Resultado negativo documentado: tentamos extrair a rigidez de piramidalização do próprio Hessiano, mas não deu ganho — os impropers continuam pelas regras genéricas do DYFF, não por xTB.

## 8. Não-ligados

- LJ estilo OPLS (11 tipos), não os parâmetros nativos do DYFF.
- Hidrogênios polares têm LJ suavizado (`soften_polar_hydrogens`) — evita over-binding em pontes de H.
- Água tem LJ calibrado à parte (constantes próprias, não genéricas).
- **DYFF-G2LJ-1.0 (2026-11-25, opcional, experimental — nome de trabalho durante a campanha: "Método 10"):** uma entidade **separada e versionada à parte do DYFF-1.0-EH**, construída sobre um sistema DYFF já montado (reaproveita só os termos ligados/tipagem) — nunca uma versão ou parte do DYFF-1.0-EH em si, para que uma correção num não force o outro a esperar. Sigma vem da polarizabilidade α(0) do próprio GFN2-xTB, epsilon do seu C6 — nenhum valor do UFF em lugar nenhum, ao contrário do esquema acima. Calibrado (sigma do átomo pesado ×1,2; epsilon de todo hidrogênio ×0,20) e validado contra a NCI Atlas (r=0,83–0,89, sem ajuste algum), RMSD estrutural (melhor que o DYFF de produção em 11/12 moléculas do FreeSolv) e proteína-ligante fora da amostra (PL-REX, exceto sítios com Zn catalítico) — ver `DYFF_validation/dyff_validation_Nov_17_2026/10_lj_hybridization/report_method10.html`. **Não é o padrão**: a água líquida sobre-liga ~2,4× com esse modelo (mesmo relatório, "água líquida"), problema não resolvido — por isso o oxigênio da água mantém o LJ TIP3P mesmo quando esse modelo é escolhido. Implementado em `src/pdynamo/dyff_g2lj.py` (`apply_dyff_g2lj`, tabela `src/pdynamo/data/dyff_g2lj.json`, 39 classes + campo `"version"` — recalibrações bumpam esse campo, nunca uma string hard-coded), **fora do submódulo `src/dyff-1.0eh`** por design; opt-in via `lj_model="g2lj"` em `session.define_MMModel` e em todo caminho que o alimenta (Builder > Force Field Settings, Prepare DYFF System, terminal `dyff ljmodel=g2lj`). Átomos fora das 39 classes (metais, lantanídeos, boranos...) simplesmente mantêm o LJ nativo UFF do DYFF, sem quebrar.

## 9. Validação (resumo)

- 928 Hessianos DFT (QCArchive): Seminário+xTB reduz RMSE de frequência de ~180 para ~59–126 cm⁻¹ dependendo do nível.
- SPICE (dipeptídeos capeados): forças/energias contra DFT.
- Metaloproteínas (14 PDBs): desvio de distância metal-doador ≤ 0.1–0.5 Å na maioria dos sítios — mas essa tabela **não** media ângulo, que é onde o bug de 2026-11-16 apareceu.
- Proteína-ligante: PLA15, PL-REX, OpenFF Protein-Ligand Benchmark, PLINDER (não PDBbind/Binding MOAD).

## 10. Pontos em aberto

- Cofatores metálicos complexos: heme ainda não suportado. Clusters Fe-S: [2Fe-2S] suportado e validado (6LK1, 0.90 Å); [4Fe-4S] (cubano) implementado em 2026-11-17 mas **experimental** — mesma máquina genérica (detecção por composição, ligações por distância, tipo forçado, fallback de fase gasosa) funcionou sem nenhuma exceção nova, mas o ângulo S-em-ponte (`S:Tet:+2:fs`) só foi calibrado para o rombo [2Fe-2S] e está mensuravelmente errado para o ângulo mais estreito do cubano. Em ambos os casos, a ligação Fe-S em ponte ajustada pelo Hessian sai mais curta/rígida que o cristal — problema ainda aberto, ver `fraglib/reports/fraglib_status.md` seções 18/18.1. [3Fe-4S] e qualquer estado de redução não-padrão ainda caem no erro "not supported".
- DFT (ORCA) como alternativa ao xTB está na interface mas **desligado** (não implementado).
- A correção de âncoras do item 4 só foi revalidada no 1ZNF — os outros 5 sítios metálicos da tabela de validação e os fragmentos de torção da biblioteca de resíduos passam pelo mesmo mecanismo e ainda não foram re-rodados.
