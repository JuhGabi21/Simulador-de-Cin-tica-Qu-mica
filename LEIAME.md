# Simulação de Cinética Química

Aplicativo em **Python puro (Tkinter, sem dependências externas)** que simula a
reação clássica entre bromato, brometo e ácido e determina, a partir dos dados
simulados, a **ordem de reação** de cada reagente e a **constante de velocidade**.

```
BrO3-  +  5 Br-  +  6 H+   ->   3 Br2  +  3 H2O
```

É uma reimplementação em Python do recurso educacional aberto *Simulação de
Cinética Química* (UTFPR, 2021), que era um executável em Visual Basic para
Windows. Esta versão roda em qualquer sistema com Python, tem o tratamento de
dados integrado (o original exigia copiar os dados para outra aba à mão) e
mostra diagnósticos da qualidade do experimento.

---

## 1. Como rodar

Requisitos: Python 3.8 ou superior. Nada de `pip install`.

```bash
python simulacao_cinetica.py
```

No Windows, se `python` não for reconhecido, use `py simulacao_cinetica.py`.
O Tkinter já vem no instalador oficial do Windows; no Linux, instale com
`sudo apt install python3-tk`.

Para conferir o modelo sem abrir a janela (útil em laboratório ou por SSH):

```bash
python simulacao_cinetica.py --teste
```

A saída mostra onze checagens — as três formas integradas, o método integral, as
ordens com e sem ruído, k com e sem ruído, a leitura de números com vírgula, o
critério de isolamento e a construção da interface — e termina com
`Todas as checagens passaram.` Se não houver tela (servidor, SSH), a checagem da
interface é apenas pulada.

---

## 2. O que o app faz, aba por aba

| Aba | O que faz |
| --- | --- |
| **1. Introdução** | A reação, os dois métodos de determinação da lei de velocidade e as regras do experimento. |
| **2. Simulação** | Escolhe o reagente isolado, as concentrações, o tempo e o erro; gera a tabela e o gráfico de [J] × t, avisa se o isolamento está ruim e exporta CSV. |
| **3. Método integral** | Recebe os dados (ou puxa da simulação), ajusta as três formas integradas (n = 0, 1 e 2), mostra inclinação e r² de cada uma e aponta a ordem que lineariza. Calcula a velocidade inicial v0. |
| **4. Velocidades iniciais** | Guarda a série de experimentos e faz o gráfico log v0 × log [J]0; o coeficiente angular **é** a ordem em relação àquele reagente. |
| **5. Lei de velocidade** | O estudante digita sua proposta, o programa confere, calcula k com todos os experimentos e gera um relatório em texto para entregar. |

### Como o app calcula

**Modelo.** Com o reagente J isolado, as concentrações dos outros ficam
praticamente constantes e a equação de velocidade se reduz a
`d[J]/dt = -ν·k_obs·[J]^n`, cuja solução é exata:

| ordem n | forma integrada | gráfico linear |
| --- | --- | --- |
| 0 | `[J] = [J]0 − ν·k_obs·t` | [J] × t |
| 1 | `ln[J] = ln[J]0 − ν·k_obs·t` | ln[J] × t |
| 2 | `1/[J] = 1/[J]0 + ν·k_obs·t` | 1/[J] × t |

**Método integral.** Ajusta as três retas por mínimos quadrados e escolhe a de
maior r². A ordem verdadeira é a que lineariza os dados.

**Velocidade inicial.** Derivada numérica em t = 0: usa só o trecho inicial do
experimento (os pontos até a concentração variar 20 %, no mínimo 5) e ajusta uma
parábola **ponderada por 1/c²**, tomando o coeficiente linear. A ponderação é
necessária porque o ruído do simulador é proporcional à concentração: com pesos
iguais, 1 % de ruído desloca v0 entre 10 % e 30 %. O ajuste também é mais estável
que `(c1 − c0)/Δt`, que subestima v0 porque a curva já se encurvou no primeiro
intervalo.

**Método das velocidades iniciais.** `log v0 = log k' + n·log[J]0`, portanto o
coeficiente angular do gráfico log-log é a ordem n.

**Constante de velocidade.** v0 é velocidade de *consumo* da espécie isolada,
não da reação: `d[J]/dt = −ν·v`. Por isso
`k = v0 / (ν · [BrO3-]^p · [Br-]^q · [H+]^r)`, com ν = 6 para H⁺, 5 para Br⁻ e
1 para BrO₃⁻. Sem essa divisão k sai multiplicado pelo coeficiente
estequiométrico e a média da série perde o sentido. O programa reporta média e
desvio.

**Ruído experimental.** Níveis de 0 %, 1 %, 10 % e 50 % de erro aleatório
simétrico, mais um desvio sistemático de 0,1 %, que é a mesma estrutura do
simulador original. Com 0 % os dados são exatos.

**Fidelidade ao original.** k = 2,025 L³·mol⁻³·s⁻¹, ordens 1 (bromato),
1 (brometo) e 2 (H⁺), coeficientes estequiométricos 1, 5 e 6 — os mesmos valores
e as mesmas formas integradas do código VB do REA.

---

## 3. Roteiro para a demonstração (≈ 5 minutos)

Use os valores sugeridos pelo guia do REA: são três séries, cada uma isolando
um reagente.

**Série A — isolando o ácido (H⁺).** Mantenha [BrO3-] = [Br-] = 0,3 e varie
[H+] em 0,005; 0,0025 e 0,001. Intervalo 1 s, tempo total 60 s, erro 1 %.

**Série B — isolando o bromato (BrO3-).** Mantenha [H+] = 0,2 e [Br-] = 0,3 e
varie [BrO3-] em 0,002; 0,001 e 0,0005.

**Série C — isolando o brometo (Br-).** Mantenha [H+] = 0,1 e [BrO3-] = 0,3 e
varie [Br-] em 0,002; 0,001 e 0,0005.

Em cada experimento: aba 2 → Simular → *Enviar para o método integral* → aba 3
→ Analisar → *Adicionar à série*. Depois de nove experimentos, aba 4 → *Analisar
ordens* e aba 5 → propor a lei e *Conferir*.

Resposta esperada: **ordem 1 no bromato, 1 no brometo, 2 no H⁺, ordem global 4**,
com k próximo de 2,025.

---

## 4. O que dizer na defesa do trabalho

- **Por que isolar um reagente?** Para reduzir uma lei de velocidade com três
  concentrações variáveis a uma equação de uma variável só, cuja solução é
  conhecida. Só assim a ordem pode ser lida de um gráfico linear.
- **Por que a ordem é a do melhor r²?** Porque cada ordem impõe uma forma
  diferente de linearizar os dados; apenas a ordem verdadeira transforma a curva
  em reta.
- **Por que dois métodos?** O integral usa a série temporal completa de um
  experimento; o das velocidades iniciais usa apenas o começo e compara vários
  experimentos. Quando os dois concordam, o resultado é confiável.
- **O que acontece se eu não isolar?** As concentrações dos outros reagentes
  caem junto, a forma integrada deixa de valer e a ordem sai fracionária e
  errada — o programa avisa antes de simular e mostra o consumo no primeiro
  intervalo.
- **Por que k varia entre experimentos?** Porque há ruído experimental e porque
  v0 é uma extrapolação; por isso se reporta média e desvio, não um valor único.

---

## 5. Limitações honestas

- O modelo considera a reação **irreversível** e com **etapa determinante única**;
  a reversibilidade do bromo e a formação de intermediários não são modeladas.
- A temperatura é fixa (o k tabelado corresponde a uma condição experimental);
  não há dependência de Arrhenius implementada.
- O critério de isolamento aceita a partir de 20× (o guia recomenda 50–100×);
  abaixo de 50× o programa avisa que a ordem pode sair imprecisa.
- Quando Δt é grande (conversão acima de 20 % no primeiro intervalo), o v0 fica
  subestimado; a aba 2 avisa e sugere Δt menor.
- Com ruído de 1 %, k sai cerca de 0,7 % abaixo do valor de referência (viés da
  janela de ajuste) e a ordem de cada reagente oscila ±0,3, porque são só três
  experimentos por série. Com ruído zero, k volta a 2,01 e as ordens a 2,00 /
  1,00 / 1,00.

---

## Arquivos

| Arquivo | Conteúdo |
| --- | --- |
| `simulacao_cinetica.py` | O aplicativo completo (interface + modelo + tratamento de dados + checagens). |
| `LEIAME.md` | Este guia. |

Referência: FARIA, L. M. de L.; GOMES, M. J. C. *Guia didático do recurso
educacional aberto “Simulação de Cinética Química”*. Curitiba: UTFPR, 2021.
