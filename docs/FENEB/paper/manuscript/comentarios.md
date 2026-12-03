# Comentários, Revisões e Sugestões para o Manuscrito FENEB

**Artigo:** *Free-Energy Nudged Elastic Band in pDynamo: Implementation, Comparison with the Original Formulation, and QC/MM Case Studies*  
**Arquivo principal:** `docs/FENEB/paper/manuscript/manuscript.md`  
**Data:** 30 de Novembro de 2026  
**Autores:** José Fernando Bachega, Mariana Klein, Johnathan Semelak, Dário A. Estrin, Martin J. Field  

---

## Índice

1. [Resumo das Revisões Gerais do Manuscrito](#1-resumo-das-revisões-gerais-do-manuscrito)
2. [Aprofundamento da Discussão (Seção 6)](#2-aprofundamento-da-discussão-seção-6)
3. [Sugestões Detalhadas de Novas Figuras](#3-sugestões-detalhadas-de-novas-figuras)
4. [Diagnóstico Técnico: Resolução das Figuras no PDF](#4-diagnóstico-técnico-resolução-das-figuras-no-pdf)
5. [Diagnóstico Técnico: Correção das Equações no Markdown](#5-diagnóstico-técnico-correção-das-equações-no-markdown)
6. [Expansão Didática da Seção 2 (Theory and Methods) para Não-Especialistas](#6-expansão-didática-da-seção-2-theory-and-methods-para-não-especialistas)
7. [Lista de Referências Bibliográficas Adicionadas](#7-lista-de-referências-bibliográficas-adicionadas)

---

## 1. Resumo das Revisões Gerais do Manuscrito

* **Eliminação de todos os marcadores `[TODO]`**:
  * Metadados, afiliações completas e identificação do autor correspondente inseridos no cabeçalho YAML.
  * Resumo (*Abstract*) polido e conciso, ressaltando os avanços de implementação (algoritmo FIRE, alinhamento de Kabsch, execução remota via HPC e análise com *moving-block bootstrap*).
  * Introdução fundamentada historicamente e metodologicamente, contrastando o FENEB com métodos de cadeia de estados em superfície de energia potencial (NEB, CI-NEB, *string method*) e técnicas de amostragem aumentada com coordenadas coletivas reduzidas (Umbrella Sampling, WHAM, Umbrella Integration, Metadynamics, ABF).
  * Conclusões consolidadas destacando a disponibilização aberta no pDynamo3 / EasyHybrid.
* **Padronização Estrita da Nomenclatura**:
  * Em conformidade com as regras do projeto EasyHybrid, o termo **QC/MM** (*Quantum-Chemical / Molecular Mechanical*) foi rigorosamente utilizado em todas as ocorrências, eliminando variações como QM/MM.

---

## 2. Aprofundamento da Discussão (Seção 6)

A discussão do artigo foi estruturada em 4 eixos temáticos essenciais:

### 2.1 Critérios de Convergência em Caminhos de Energia Livre a Temperatura Finita (§6.1)
* **Gradiente Determinístico vs. Força Média Estocástica:** No NEB convencional (em superfície de energia potencial estática), os gradientes atômicos $\nabla V(\mathbf{x})$ são determinísticos e tendem assintoticamente a zero nos pontos estacionários. Critérios de tolerância como $|\mathbf{F}_\perp| < 0.05\text{ kcal mol}^{-1}\text{ Å}^{-1}$ são matematicamente bem-definidos.
* **Piso de Ruído Térmico:** No FENEB, as forças que guiam a cadeia são médias termodinâmicas $\langle \mathbf{F}_i \rangle$ obtidas de trajetórias curtas de dinâmica molecular. Devido às flutuações térmicas naturais, a força média possui uma incerteza estatística intrínseca:
  $$\sigma_F \approx \sqrt{\frac{2 k_\mathrm{B} T k \, \tau_v}{t_\mathrm{sim}}}$$
  Para os parâmetros típicos ($k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$, $T = 300\text{ K}$, $t_\mathrm{sim} = 5\text{--}10\text{ ps}$), $\sigma_F$ situa-se entre $0.35$ e $0.60\text{ kcal mol}^{-1}\text{ Å}^{-1}$ ($1.5\text{--}2.5\text{ kJ mol}^{-1}\text{ Å}^{-1}$).
* **Por que tolerâncias fixas baixas falham:** Exigir uma tolerância estática abaixo do ruído (como a tolerância padrão de $2.0\text{ kJ mol}^{-1}\text{ Å}^{-1} \approx 0.48\text{ kcal mol}^{-1}\text{ Å}^{-1}$) faz com que o otimizador persiga ruído térmico indefinidamente. O platô de $\sim 5\text{ kcal mol}^{-1}\text{ Å}^{-1}$ observado no alanina dipeptídeo por Semelak et al. reflete o equilíbrio estacionário das forças perpendiculares frente à dispersão térmica entre as réplicas.
* **Três Critérios Estatísticos Recomendados:**
  1. *Razão sinal-ruído:* Finalizar a otimização quando a força perpendicular média se aproximar do piso de ruído térmico ($|\langle \mathbf{F}_\perp \rangle| \approx \sigma_F$).
  2. *Estacionariedade e teste de drift:* A barreira e o perfil devem ser estáveis nos últimos 10 a 20 passos, com a diferença entre as metades da janela sendo menor que o erro padrão bootstrap ($|\Delta A_\mathrm{drift}| < \mathrm{SE}$).
  3. *Métrica de deslocamento:* O deslocamento quadrático médio das imagens ($\mathrm{RMSD}(\Delta \mathbf{z})$) deve ser menor que a largura térmica da restrição ($\sigma_x = \sqrt{k_\mathrm{B}T / (2k)} \approx 0.03\text{ Å}$).

### 2.2 Escolha de Coordenadas de Reação: Tethers Cartesianos vs. Coordenadas Internas (§6.2)
* **Vantagens do RCS Cartesiano:** Permite iniciar caminhos por interpolação linear direta entre estruturas 3D de reagente e produto, dispensando a necessidade de formular coordenadas coletivas não-lineares complexas em sistemas macromoleculares (como os 39D de LinB e 192D de $\beta$-PGMase).
* **Armadilhas do RCS Cartesiano e Alinhamento Obrigatório:**
  * Coordenadas cartesianas absolutas não são invariantes sob translação e rotação global. Em sistemas não-periódicos ou sítios ativos móveis, a rotação térmica faz as réplicas derivarem e esticarem o comprimento da banda, inflando a força perpendicular para $>14\text{ kcal mol}^{-1}\text{ Å}^{-1}$ e superestimando a barreira em $\sim 1.6\text{ kcal mol}^{-1}$. A superposição de Kabsch (`alignImages = True`) é mandatória.
  * *Atrito ortogonal:* Restringir posições cartesianas de 13 a 64 átomos trava modos de relaxamento lentos do solvente e da proteína circundante, explicando a diferença observada no LinB entre o FENEB ($16.8\text{ kcal mol}^{-1}$) e o Umbrella Sampling 1D com coordenada de distância ($19.6\text{ kcal mol}^{-1}$).

### 2.3 Comparação Metodológica: FENEB vs. Umbrella Sampling e Metadynamics (§6.3)
* **Escala Dimensional:** O Umbrella Sampling convencional (US/WHAM) requer a sobreposição de distribuições espaciais, tornando-se computacionalmente inviável para $D \ge 3$ ($\sim M^D$ janelas). A Metadynamics perde eficiência rapidamente em $D > 3\text{--}4$ devido à dispersão difusa de gaussianas.
* O FENEB discretiza apenas a curva unidimensional do caminho imersa no espaço $D$-dimensional, requerendo apenas $N$ réplicas independentemente da dimensionalidade $D$.
* **Custo Computacional Comparado:** Embora o US execute janelas independentes em uma única passagem, o FENEB opera em ciclos iterativos de curta duração (5–10 ps por réplica). Para LinB (60 imagens, 50 iterações), o tempo total de amostragem foi de 15 ns, comparável a um protocolo padrão de US (30 janelas $\times$ 500 ps), com a vantagem de não exigir a calibração prévia de uma coordenada coletiva ideal.

### 2.4 Dinâmica dos Otimizadores: FIRE vs. Regras Heurísticas (§6.4)
* A regra original de Semelak et al. atua como um método de descida com passos discretos (0.005 a 0.0001 Å), que sofre com oscilações transversais em vales curvos de energia livre.
* O algoritmo FIRE utiliza massa e inércia fictícias para acelerar ao longo do vale e frear ativamente quando oscilações se manifestam, reduzindo o número de iterações em mais de 70%.
* O ruído térmico em forças de MD pode causar a redução contínua do passo de tempo $\Delta t$ no FIRE convencional; a implementação de um piso de passo de tempo ($\Delta t_\mathrm{min}$) no `pyFENEB` previne o congelamento numérico (*freeze-out*).

---

## 3. Sugestões Detalhadas de Novas Figuras

Estas 5 sugestões foram adicionadas ao texto do artigo como notas destacadas em vermelho:

### Sugestão 1: Histogramas de Distribuição e Sobreposição entre Imagens
* **Local no texto:** Seção 2.3 (*Free-Energy Profile Integration*).
* **Conteúdo:** Gráfico com os histogramas de amostragem $P(\xi)$ de réplicas consecutivas ao longo do caminho reativo (ex.: ciclohexano ou LinB).
* **Objetivo:** Demonstrar visualmente que a constante de força ($k = 1046\text{ kJ mol}^{-1}\text{ Å}^{-2}$) assegura espaçamento $\Delta s \le 2\text{--}3\sigma_x$ e uma sobreposição térmica contínua e sem lacunas, comprovando a validade da integração trapezoidal.

### Sugestão 2: Workflow e Interface Gráfica Interativa do EasyHybrid
* **Local no texto:** Seção 3.5 (*EasyHybrid Graphical Interface and Remote Dispatch*).
* **Conteúdo:**
  * **Painel (a):** Janela de configuração do FENEB exibindo a organização em três níveis (*Basic*, *Advanced*, *Expert*) e a seleção visual de átomos no visualizador 3D.
  * **Painel (b):** Janela de Análise do FENEB com o perfil interativo, intervalos de confiança bootstrap (95%), matriz de sobreposição e visualização 3D das estruturas inspecionadas por clique.
* **Objetivo:** Destacar a usabilidade, acessibilidade e diferencial prático da ferramenta para a comunidade de modelagem molecular.

### Sugestão 3: Comparativo de Desempenho dos Otimizadores (FIRE vs. Heurística Original)
* **Local no texto:** Seção 5.2 / Seção 6.4.
* **Conteúdo:** Gráfico comparativo de convergência (número de iterações vs. comprimento da banda e evolução da barreira de energia livre) confrontando o FIRE com a regra de passos heurísticos de Semelak et al. para o ciclohexano ou alanina dipeptídeo.
* **Objetivo:** Demonstrar empiricamente como o FIRE converge a cadeia de estados em menos de 20 iterações (redução de mais de 70% no tempo de cálculo), superando vales curvos sem oscilações transversais excessivas.

### Sugestão 4: Representação Estrutural 3D dos RCS nos Sítios Ativos Enzimáticos
* **Local no texto:** Seção 5.3 (*Haloalkane Dehalogenase LinB* e $\beta$-PGMase).
* **Conteúdo:**
  * **Painel (a):** Sítio ativo de LinB destacando os 13 átomos do RCS cartesiano (Asp108 e 1-clorobutano), distâncias críticas de ataque $\mathrm{C2}\text{--}\mathrm{OD1}$ e quebra $\mathrm{C2}\text{--}\mathrm{CL1}$, comparando a banda inicial linear com a banda relaxada no estado de transição.
  * **Painel (b):** Sítio ativo da $\beta$-fosfoglicomutase evidenciando os 64 átomos do RCS (G16P, Asp8, Asp10, $\mathrm{Mg}^{2+}$ e águas coordenadas), com setas dos vetores de deslocamento atômico durante a transferência acoplada de fosforila e próton.
* **Objetivo:** Fornecer clareza visual química imediata aos leitores sobre a natureza dos tethers cartesianos em macromoléculas.

### Sugestão 5: Diagnóstico de Ruído Térmico e Limite de Força Perpendicular
* **Local no texto:** Seção 6.1 (*Convergence Criteria in Finite-Temperature Path Optimization*).
* **Conteúdo:**
  * **Painel (a):** Histórico da força perpendicular por iteração confrontada com a distribuição do ruído instantâneo ($\sigma_F$) e a linha do piso de ruído analítico ($\sigma_F \approx \sqrt{2 k_\mathrm{B} T k \tau_v / t_\mathrm{sim}}$).
  * **Painel (b):** Estabilidade da barreira e teste de *drift* entre as duas metades da janela de análise ($\Delta A_\mathrm{drift}$ vs. $\mathrm{SE}$).
* **Objetivo:** Comprovar graficamente por que tolerâncias determinísticas estritas abaixo do ruído são inalcançáveis e validar os critérios estatísticos de convergência propostos.

---

## 4. Diagnóstico Técnico: Resolução das Figuras no PDF

* **Problema Original:** As figuras apareciam em branco no PDF compilado a partir da pasta `docs/FENEB/paper/manuscript/latex/` (o arquivo PDF gerado tinha apenas ~413 KB).
* **Causa Identificada:** O arquivo `manuscript.md` referenciava as imagens com o caminho relativo `../figures/paper/Fig*.png`. Quando o `pdflatex` era executado dentro de `latex/`, esse caminho buscava dentro de `manuscript/figures/paper/`, que não existia fisicamente, pois a pasta `figures/` está na raiz do paper (`docs/FENEB/paper/figures/`). O compilador ativava o modo *draft*, gerando caixas em branco.
* **Solução:**
  1. Criação do symlink `docs/FENEB/paper/manuscript/figures -> ../figures`.
  2. Adição do pacote `xcolor` no arquivo `header.tex`.
  3. Recompilação completa via pandoc e pdflatex. O arquivo PDF final expandiu para **1.61 MB**, com todas as imagens presentes em alta resolução nas páginas 7, 12, 13, 14, 16 e 17.

---

## 5. Diagnóstico Técnico: Correção das Equações no Markdown

* **Problema Original:** Diversas equações apareciam corrompidas, com código bruto ou caixas vermelhas de erro em visualizadores de Markdown (como VS Code, GitHub, Obsidian ou Typora).
* **Causas e Correções Realizadas:**
  1. **Comando `\AA` no modo matemático (29 ocorrências):**
     * *Problema:* No LaTeX tradicional, `\AA` é um comando de texto para Ångström. Em motores de visualização Markdown (KaTeX e MathJax), `\AA` não existe no modo matemático, disparando o erro `KaTeX parse error: Undefined control sequence: \AA` e quebrando toda a fórmula.
     * *Correção:* Substituído por `\text{Å}`, que é perfeitamente interpretado tanto por KaTeX/MathJax quanto pelo pdflatex (já configurado via `\DeclareUnicodeCharacter{00C5}{\AA{}}`).
  2. **Colisão de `<` e `>` com tags HTML (Eq. 3 da tangente):**
     * *Problema:* A expressão `A_{i+1} < A_i < A_{i-1}` continha `< A_i <`, que era interpretada por parsers CommonMark como uma tag HTML inválida (`<A_i>`), corrompendo o bloco.
     * *Correção:* Substituído por `\gt` e `\lt` (`A_{i+1} \gt A_i \gt A_{i-1}` e `A_{i+1} \lt A_i \lt A_{i-1}`).
  3. **Equações em bloco (`$$`) em linha única:**
     * *Problema:* No padrão GitHub Flavored Markdown (GFM), expressões em bloco exigem delimitadores `$$` em linhas separadas com linhas em branco antes e depois. O formato `$$equação$$` em uma linha única era tratado como inline ou ignorado.
     * *Correção:* Todas as 8 equações principais foram formatadas com `$$` isolados em linhas exclusivas.
  4. **Travessões Unicode en-dash (`–`) dentro de cifras `$ ... $`:**
     * *Problema:* Caracteres como `–` em `$1.5–2.5$` ou `$\xi = d(\mathrm{C2}–\mathrm{CL1})$` geravam `Unexpected token` no KaTeX.
     * *Correção:* Substituídos por `--` e `-` ASCII.
  5. **Letra grega inline com hífen colado (`$\beta$-`):**
     * *Problema:* Dificultava a identificação do fechamento do cifrão `$` em certos parsers.
     * *Correção:* Substituído pelo caractere UTF-8 nativo `β-phosphoglucomutase`, que é renderizado sem delimitadores matemáticos no Markdown e mapeado com precisão no LaTeX via `header.tex`.

---

## 6. Expansão Didática da Seção 2 (Theory and Methods) para Não-Especialistas

A Seção 2 do manuscrito foi reescrita para tornar cada conceito matemático e físico acessível a pesquisadores de áreas afins (como bioquímicos experimentais ou biólogos estruturais):

| Conceito | Explicação Intuitiva Adicionada ao Texto |
|---|---|
| **Coordenadas Cartesianas ($\mathbf{x} \in \mathbb{R}^{3N_\mathrm{atoms}}$)** | A lista completa das posições tridimensionais $(x, y, z)$ de todos os átomos da simulação (proteína, ligantes, água e íons). |
| **Espaço de Coordenadas de Reação (RCS, $\boldsymbol{\xi}(\mathbf{x})$)** | Um **filtro de redução de dimensionalidade**: enquanto uma enzima possui dezenas de milhares de átomos em movimento, o evento químico é governado por poucos átomos reativos. O RCS filtra as variáveis essenciais (distâncias, ângulos ou posições atômicas chave), deixando o restante do solvente e da proteína livre para relaxar. |
| **Cadeia de Estados / Réplicas / Imagens ($\mathbf{z}_1, \dots, \mathbf{z}_N$)** | A analogia dos **quadros de um rolo de filme**: uma reação química com barreira energética alta é um evento raro que levaria milissegundos a segundos para ocorrer espontaneamente em dinâmica molecular comum; a cadeia de réplicas discretiza esse caminho contínuo em $N$ fotogramas interligados que cobrem do reagente ao produto passando pelo estado de transição. |
| **Restrição Harmônica ($E_i(\mathbf{x}) = k \sum (\xi_d - z_{i,d})^2$)** | Conjunto de **molas virtuais parabólicas**: em temperatura ambiente, um intermediário de alta energia rolaria espontaneamente de volta para o poço do reagente ou do produto; as molas virtuais mantêm as coordenadas atômicas no alvo $\mathbf{z}_i$ para que o ambiente local possa ser termicamente amostrado. |
| **Constante de Força ($k$)** | A **rigidez da mola virtual**: calibrada para manter os átomos no alvo sem congelar artificialmente as vibrações das ligações químicas. |
| **Dinâmica Langevin** | Simulação que aplica atrito e colisões térmicas aleatórias com um banho virtual à temperatura $T$. |
| **Força Média Termodinâmica ($\langle \mathbf{F}_i \rangle$)** | **Terceira Lei de Newton aplicada à energia livre**: se a molécula está em uma encosta da superfície de energia livre, ela tenta deslizar morro abaixo; a mola virtual puxa na direção oposta para segurá-la. A deformação média da mola $\langle \boldsymbol{\xi} - \mathbf{z}_i \rangle$ mede diretamente a inclinação e a direção do declive de energia livre naquele ponto. |
| **Vetor Tangente ($\hat{\boldsymbol{\tau}}_i$) e Tangente Melhorada** | A direção de progresso da reação. O método aprimorado de Henkelman–Jónsson olha preferencialmente para a réplica com maior energia livre, impedindo que o caminho corte caminho através de barreiras altas ou forme nós (*kinks*). |
| **Força Perpendicular ($\mathbf{F}_{i,\perp}$)** | Princípio central do NEB: se as réplicas escorregassem livremente, elas desceriam e se acumulariam nos poços do reagente e do produto, esvaziando o topo da barreira. Ao **subtrair a componente paralela à tangente**, sobra apenas a força perpendicular, que empurra as réplicas lateralmente para o fundo do vale (o caminho de menor energia livre) sem alterar sua posição na reação. |
| **Molas Longitudinais vs. Redistribuição** | Mecanismos para manter as réplicas uniformemente espaçadas ao longo do caminho, como contas em um colar de pérolas. |
| **Otimizador FIRE** | Simulação de partículas fictícias com massa e inércia: acelera em descidas longas e freia imediatamente assim que a força se opõe ao movimento, alcançando convergência mais rápida do que métodos de passos discretos. |
| **Energia Livre de Helmholtz ($A$)** | Potencial termodinâmico que governa equilíbrios e taxas cinéticas em temperatura finita, combinando a energia potencial eletrônica com a **entropia vibracional e a reorganização de milhares de moléculas de água e aminoácidos**. |
| **Integração de Linha da Força Média** | O cálculo do **trabalho reversível total** para mover o sistema ao longo do caminho, integrando a força média ao longo do comprimento de arco $s$ (regra trapezoidal) sem precisar calcular histogramas de probabilidades multidimensionais. |
| **Largura Térmica ($\sigma_x$) e Sobreposição de Janelas** | A amplitude natural de oscilação térmica de um átomo na mola. As réplicas precisam estar a distâncias $\Delta s \le 2\text{--}3\sigma_x$ para que as flutuações se sobreponham continuamente, evitando "pontos cegos" de amostragem ao longo da reação. |
| **Tempo de Autocorrelação ($\tau_\mathrm{int}$, Sokal)** | Medida de **memória estatística**: como as réplicas se movem pouco entre passos consecutivos, iterações sucessivas são correlacionadas; o tempo de autocorrelação indica quantos passos precisam transcorrer para se obter uma medição estatisticamente independente. |
| **Tamanho Efetivo de Amostra ($N_\mathrm{eff}$)** | A quantidade real de observações estatisticamente independentes ($N_\mathrm{eff} = W / (2\tau_\mathrm{int})$). Evita ilusões de precisão ao lidar com dados correlacionados no tempo. |
| **Moving-Block Bootstrap** | Reamostragem estatística em blocos temporais contíguos de comprimento $b \approx 2\tau_\mathrm{int}$, que preserva a correlação temporal e gera intervalos de confiança de 95% realistas sem assumir distribuições gaussianas ideais. |
| **Métrica de Drift ($\Delta A_\mathrm{drift}$)** | Teste de estabilidade que compara a barreira média da primeira metade com a da segunda metade da janela de análise para assegurar que a otimização terminou e o sistema está apenas flutuando em torno do caminho convergido. |

---

## 7. Lista de Referências Bibliográficas Adicionadas

1. Warshel, A.; Levitt, M. *J. Mol. Biol.* **1976**, 103, 227–249.
2. Garcia-Viloca, M.; Gao, J.; Karplus, M.; Truhlar, D. G. *Science* **2004**, 303, 186–195.
3. Senn, H. M.; Thiel, W. *Angew. Chem. Int. Ed.* **2009**, 48, 1198–1229.
4. Sousa, S. F.; Fernandes, P. A.; Ramos, M. J. *Phys. Chem. Chem. Phys.* **2007**, 9, 4009–4028.
5. Warshel, A. *Computer Modeling of Chemical Reactions in Enzymes and Solutions*; John Wiley & Sons: New York, 1991.
6. Hensen, U. et al. *PLoS Comput. Biol.* **2012**, 8, e1002511.
7. Bolhuis, P. G. et al. *Annu. Rev. Phys. Chem.* **2002**, 53, 291–318.
8. Dellago, C.; Bolhuis, P. G.; Geissler, P. L. *Adv. Chem. Phys.* **2002**, 123, 1–78.
9. Sheppard, D.; Terrell, R.; Henkelman, G. *J. Chem. Phys.* **2008**, 128, 134106.
10. Jónsson, H.; Mills, G.; Jacobsen, K. W. *Classical and Quantum Dynamics in Condensed Phase Simulations*; World Scientific, 1998; pp 385–404.
11. Henkelman, G.; Jónsson, H. *J. Chem. Phys.* **2000**, 113, 9978–9985.
12. Henkelman, G.; Uberuaga, B. P.; Jónsson, H. *J. Chem. Phys.* **2000**, 113, 9901–9904.
13. E, W.; Ren, W.; Vanden-Eijnden, E. *Phys. Rev. B* **2002**, 66, 052301.
14. E, W.; Ren, W.; Vanden-Eijnden, E. *J. Chem. Phys.* **2007**, 126, 164103.
15. Maragliano, L. et al. *J. Chem. Phys.* **2006**, 125, 024106.
16. Branduardi, D.; Gervasio, F. L.; Parrinello, M. *J. Chem. Phys.* **2007**, 126, 054103.
17. Vanden-Eijnden, E.; Venturoli, M. *J. Chem. Phys.* **2009**, 130, 194101.
18. Pan, A. C.; Sezer, D.; Roux, B. *J. Phys. Chem. B* **2008**, 112, 3432–3440.
19. Torrie, G. M.; Valleau, J. P. *J. Comput. Phys.* **1977**, 23, 187–199.
20. Kumar, S. et al. *J. Comput. Chem.* **1992**, 13, 1011–1021.
21. Kästner, J.; Thiel, W. *J. Chem. Phys.* **2005**, 123, 144104.
22. Kästner, J.; Thiel, W. *J. Chem. Phys.* **2006**, 124, 234106.
23. Laio, A.; Parrinello, M. *Proc. Natl. Acad. Sci. U.S.A.* **2002**, 99, 12562–12566.
24. Barducci, A.; Bussi, G.; Parrinello, M. *Phys. Rev. Lett.* **2008**, 100, 020603.
25. Darve, E.; Rodríguez-Gómez, D.; Pohorille, A. *J. Chem. Phys.* **2008**, 128, 144120.
26. Neha; Semelak, J. A.; Estrin, D. A.; Rosta, E. *Curr. Opin. Struct. Biol.* **2022**, 77, 102470.
27. Pietrucci, F. *Rev. Phys.* **2017**, 2, 32–45.
28. Grossfield, A. WHAM: the Weighted Histogram Analysis Method, version 2.0.11.
29. Semelak, J. A.; Zeida, A.; Foglia, N. O.; Estrin, D. A. *J. Chem. Theory Comput.* **2023**, 19, 6273–6285.
30. Field, M. J. et al. *J. Comput. Chem.* **2008**, 29, 520–536.
31. Field, M. J. *A Practical Guide to Molecular Simulation*; Cambridge University Press, 2007.
32. Bachega, J. F. et al. *J. Chem. Inf. Model.* **2026**, 66, 1286–1292.
33. Bitzek, E. et al. *Phys. Rev. Lett.* **2006**, 97, 170201.
34. Sokal, A. *Functional Integration: Basics and Applications*; NATO ASI Series; Springer, 1997; pp 131–192.
35. Burger, S.; Kussmann, J.; Ochsenfeld, C. *J. Chem. Phys.* **2021**, 155, 124105.
36. Wang, Y.; Damborský, J.; Mulholland, A. J. *Phys. Chem. Chem. Phys.* **2018**, 20, 20540–20551.
37. Tremblay, L. W. et al. *J. Am. Chem. Soc.* **2005**, 127, 5298–5299.
38. Dai, J. et al. *Biochemistry* **2006**, 45, 7818–7824.
39. Nam, K.; Cui, Q.; Gao, J.; York, D. M. *J. Chem. Theory Comput.* **2007**, 3, 486–504.
40. Marcos, E. et al. *Proteins: Struct., Funct., Bioinf.* **2010**, 78, 2898–2910.
