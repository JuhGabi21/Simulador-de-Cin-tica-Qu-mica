# -*- coding: utf-8 -*-
"""
Simulação de Cinética Química
=============================

Aplicativo didático em Python (Tkinter, sem nenhuma dependência externa) que
reproduz e amplia o Recurso Educacional Aberto "Simulação de Cinética Química"
da UTFPR (FARIA; GOMES, 2021). O experimento virtual é a clássica reação de
oxidação do brometo pelo bromato em meio ácido:

    BrO3-  +  5 Br-  +  6 H+   ->   3 Br2  +  3 H2O

O estudante escolhe as concentrações iniciais, isola um reagente de cada vez e
obtém dados de concentração em função do tempo. A partir desses dados o próprio
programa determina a ordem de reação em relação a cada reagente (método
integral e método das velocidades iniciais) e calcula a constante de velocidade.

Lei de velocidade do modelo (a ser redescoberta pelo estudante):

    v = k . [BrO3-]^1 . [Br-]^1 . [H+]^2        k = 2,025 L^3.mol^-3.s^-1

Como rodar
----------
    python simulacao_cinetica.py            -> abre a interface gráfica
    python simulacao_cinetica.py --teste    -> roda as checagens do modelo

Requisitos: Python 3.8 ou superior com Tkinter (já vem no instalador oficial do
Windows e no pacote python3-tk do Linux). Nenhum `pip install` é necessário.

Autor: (preencha seu nome)  --  Trabalho de Cinética Química
"""

import math
import random
import sys
import traceback

# ---------------------------------------------------------------------------
# 1. MODELO CINÉTICO
# ---------------------------------------------------------------------------

#: Constante de velocidade de referência, em L^3.mol^-3.s^-1.
#: Valor empregado pelo simulador original da UTFPR (FARIA; GOMES, 2021).
K_REF = 2.025

REACAO = "BrO3-  +  5 Br-  +  6 H+   ->   3 Br2  +  3 H2O"

#: ordem de reação e coeficiente estequiométrico de cada reagente.
#: O coeficiente estequiométrico define a velocidade de consumo da espécie:
#: d[J]/dt = -nu . k . [BrO3-] . [Br-] . [H+]^2
ESPECIES = {
    "H+":    {"rotulo": "H+ (ácido)",      "ordem": 2, "nu": 6},
    "BrO3-": {"rotulo": "BrO3- (bromato)", "ordem": 1, "nu": 1},
    "Br-":   {"rotulo": "Br- (brometo)",   "ordem": 1, "nu": 5},
}

#: ordem na qual os reagentes aparecem na interface.
ORDEM_EXIBICAO = ["H+", "BrO3-", "Br-"]


def rotulo(especie):
    return ESPECIES[especie]["rotulo"]


def concentracoes_iniciais(padrao=None):
    """Concentrações iniciais (mol/L) usadas como valor de partida na tela."""
    if padrao:
        return dict(padrao)
    return {"H+": 0.005, "BrO3-": 0.3, "Br-": 0.3}


# ---------------------------------------------------------------------------
# 2. UTILIDADES NUMÉRICAS
# ---------------------------------------------------------------------------

def numero(texto, padrao=None):
    """Converte texto em float aceitando vírgula ou ponto como decimal.

    Aceita '0,005', '0.005', '1.234,5' e '1,234.5'. Levanta ValueError se o
    texto não for numérico e não houver padrão.
    """
    if texto is None:
        if padrao is None:
            raise ValueError("valor vazio")
        return float(padrao)
    t = str(texto).strip().replace(" ", "").replace("\u00a0", "")
    if not t:
        if padrao is None:
            raise ValueError("valor vazio")
        return float(padrao)
    if "," in t and "." in t:
        # o separador que aparece por último é o decimal
        if t.rfind(",") > t.rfind("."):
            t = t.replace(".", "").replace(",", ".")
        else:
            t = t.replace(",", "")
    else:
        t = t.replace(",", ".")
    try:
        return float(t)
    except ValueError:
        raise ValueError("'%s' não é um número válido" % texto)


def regressao_linear(xs, ys):
    """Ajuste y = a.x + b por mínimos quadrados.

    Devolve (a, b, r2). r2 é o coeficiente de determinação.
    """
    n = len(xs)
    if n < 2:
        raise ValueError("são necessários pelo menos 2 pontos")
    if n != len(ys):
        raise ValueError("listas de tamanhos diferentes")
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        raise ValueError("os tempos são todos iguais")
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    a = sxy / sxx
    b = my - a * mx
    syy = sum((y - my) ** 2 for y in ys)
    if syy <= 0:
        r2 = 1.0 if all(abs(a * x + b - y) < 1e-15 for x, y in zip(xs, ys)) else 0.0
    else:
        sq_res = sum((y - (a * x + b)) ** 2 for x, y in zip(xs, ys))
        r2 = 1.0 - sq_res / syy
    return a, b, r2


def _resolver3(matriz, termos):
    """Resolve um sistema 3x3 por eliminação de Gauss com pivoteamento."""
    m = [list(linha) + [termos[i]] for i, linha in enumerate(matriz)]
    for col in range(3):
        pivo = max(range(col, 3), key=lambda i: abs(m[i][col]))
        if abs(m[pivo][col]) < 1e-14:
            raise ValueError("sistema degenerado")
        m[col], m[pivo] = m[pivo], m[col]
        for i in range(col + 1, 3):
            fator = m[i][col] / m[col][col]
            for j in range(col, 4):
                m[i][j] -= fator * m[col][j]
    x = [0.0, 0.0, 0.0]
    for i in (2, 1, 0):
        soma = m[i][3] - sum(m[i][j] * x[j] for j in range(i + 1, 3))
        x[i] = soma / m[i][i]
    return x


def ajuste_quadratico(xs, ys):
    """Ajuste y = c0 + c1.x + c2.x^2 por mínimos quadrados."""
    n = len(xs)
    if n < 3:
        raise ValueError("são necessários pelo menos 3 pontos")
    s = [sum(x ** k for x in xs) for k in range(5)]
    t = [sum((x ** k) * y for x, y in zip(xs, ys)) for k in range(3)]
    matriz = [[s[0], s[1], s[2]],
              [s[1], s[2], s[3]],
              [s[2], s[3], s[4]]]
    return _resolver3(matriz, t)


def transformar(concentracoes, ordem):
    """Aplica a forma integrada correspondente à ordem testada.

    ordem 0 -> [J];  ordem 1 -> ln[J];  ordem 2 -> 1/[J].
    """
    if ordem == 0:
        return list(concentracoes)
    if ordem == 1:
        for c in concentracoes:
            if c <= 0:
                raise ValueError("a ordem 1 (ln c) exige concentrações positivas")
        return [math.log(c) for c in concentracoes]
    for c in concentracoes:
        if c <= 0:
            raise ValueError("a ordem 2 (1/c) exige concentrações positivas")
    return [1.0 / c for c in concentracoes]


def ticks_agradaveis(minimo, maximo, alvo=5):
    """Gera marcas de eixo em valores 'redondos' (1, 2, 2.5, 5 x 10^n)."""
    if not (math.isfinite(minimo) and math.isfinite(maximo)):
        return [0.0, 1.0]
    if maximo - minimo < 1e-12:
        maximo = minimo + (abs(minimo) * 0.1 if minimo else 1.0)
    bruto = (maximo - minimo) / float(alvo)
    expoente = math.floor(math.log10(bruto))
    fracao = bruto / (10 ** expoente)
    passo = 10.0
    for candidato in (1.0, 2.0, 2.5, 5.0, 10.0):
        if fracao <= candidato:
            passo = candidato
            break
    passo *= 10 ** expoente
    inicio = math.floor(minimo / passo) * passo
    fim = math.ceil(maximo / passo) * passo
    marcas = []
    valor = inicio
    while valor <= fim + passo * 0.001:
        marcas.append(round(valor, 12))
        valor += passo
    if len(marcas) < 2:
        marcas = [minimo, maximo]
    return marcas


def formatar_eixo(valor, marcas):
    """Formata um número de eixo com casas decimais compatíveis com o passo."""
    if not marcas or len(marcas) < 2:
        return "%.4g" % valor
    passo = abs(marcas[1] - marcas[0])
    if passo <= 0:
        return "%.4g" % valor
    if abs(valor) >= 1e5 or (0 < abs(valor) < 1e-3):
        return ("%.2e" % valor).replace("e-0", "e-").replace("e+0", "e+")
    casas = max(0, min(6, -int(math.floor(math.log10(passo)))))
    return ("%.*f" % (casas, valor)).replace(".", ",")


# ---------------------------------------------------------------------------
# 3. SIMULAÇÃO
# ---------------------------------------------------------------------------

def fator_outros(concentracoes, isolado):
    """Produto das concentrações dos demais reagentes elevadas às suas ordens."""
    fator = 1.0
    for nome_esp, c in concentracoes.items():
        if nome_esp == isolado:
            continue
        fator *= c ** ESPECIES[nome_esp]["ordem"]
    return fator


def gerar_dados(concentracoes, isolado, dt, t_total, erro_pct, nome="", semente=None):
    """Gera a série (t, [J]) da espécie isolada.

    Com o reagente J isolado (em excesso dos demais), as concentrações dos
    outros permanecem praticamente constantes e a equação de velocidade se
    reduz a  d[J]/dt = -nu . k_obs . [J]^n,  cuja forma integrada é exata:

        n = 0 -> [J] = [J]0 - nu.k_obs.t
        n = 1 -> [J] = [J]0 . exp(-nu.k_obs.t)
        n = 2 -> 1/[J] = 1/[J]0 + nu.k_obs.t

    Devolve (linhas, meta) onde linhas = [(t, concentração), ...].
    """
    if isolado not in ESPECIES:
        raise ValueError("escolha o reagente isolado")
    if dt <= 0:
        raise ValueError("o intervalo entre medidas deve ser maior que zero")
    if t_total <= 0:
        raise ValueError("o tempo total deve ser maior que zero")
    for nome_esp, c in concentracoes.items():
        if c <= 0:
            raise ValueError("a concentração de %s deve ser positiva" % rotulo(nome_esp))

    j0 = concentracoes[isolado]
    ordem = ESPECIES[isolado]["ordem"]
    nu = ESPECIES[isolado]["nu"]
    k_obs = K_REF * fator_outros(concentracoes, isolado)

    passos = int(round(t_total / dt))
    if passos < 2:
        raise ValueError("o tempo total deve comportar pelo menos 3 medidas")
    if passos > 5000:
        raise ValueError("intervalo muito pequeno: o máximo é 5000 medidas")

    rng = random.Random(semente)
    e = max(0.0, float(erro_pct)) / 100.0

    linhas = []
    for i in range(passos + 1):
        t = i * dt
        if ordem == 0:
            c = j0 - nu * k_obs * t
        elif ordem == 1:
            c = j0 * math.exp(-nu * k_obs * t)
        else:
            c = j0 / (1.0 + j0 * nu * k_obs * t)
        c = max(c, 0.0)
        if e > 0:
            # ruído aleatório simétrico + pequeno desvio sistemático de 0,1 %
            c = c * (1.0 + rng.uniform(-e, e) + 0.001)
        # guarda-se o valor com folga de precisão; a tela mostra 6 casas
        linhas.append((round(t, 10), round(max(c, 0.0), 10)))

    meta = {
        "nome": nome or ("Exp. %s isolado" % rotulo(isolado)),
        "isolado": isolado,
        "concentracoes": dict(concentracoes),
        "dt": dt,
        "t_total": t_total,
        "erro_pct": erro_pct,
        "k_obs": k_obs,
        "nu": nu,
        "ordem": ordem,
        "j0": j0,
    }
    return linhas, meta


def conversao_inicial(linhas):
    """Fração consumida no primeiro intervalo de medida (em %)."""
    if len(linhas) < 2:
        return 0.0
    c0 = linhas[0][1]
    if c0 <= 0:
        return 100.0
    return 100.0 * (c0 - linhas[1][1]) / c0


def validar_isolamento(concentracoes, isolado, minimo=20.0):
    """O reagente isolado deve estar bem mais diluído que os demais.

    Devolve uma lista de avisos (vazia quando o critério é respeitado).
    O guia do REA recomenda 50 a 100 vezes; adotamos 20 como piso e avisamos
    que abaixo de 50 a ordem obtida tende a sair imprecisa.
    """
    avisos = []
    j0 = concentracoes[isolado]
    for nome_esp, c in concentracoes.items():
        if nome_esp == isolado:
            continue
        razao = c / j0 if j0 > 0 else 0
        if razao < minimo:
            avisos.append(
                "%s está apenas %.0f vezes mais concentrado que %s. "
                "Isole-o com pelo menos 20x (o ideal é 50x a 100x)."
                % (rotulo(nome_esp), razao, rotulo(isolado))
            )
        elif razao < 50:
            avisos.append(
                "%s está %.0f vezes mais concentrado que %s: aceitável, "
                "mas a ordem pode sair imprecisa (ideal: 50x a 100x)."
                % (rotulo(nome_esp), razao, rotulo(isolado))
            )
    return avisos


def velocidade_inicial(tempos, concentracoes, conversao_max=0.20, maximo=60,
                       minimo_pontos=5):
    """Velocidade inicial por derivação numérica na origem.

    Usa apenas o trecho inicial do experimento — os pontos até que a
    concentração tenha variado 20 % (no mínimo 5, no máximo 60 pontos) — e
    ajusta uma parábola ponderada, tomando o coeficiente linear, que é a
    derivada em t = 0:

        v0 = |d[J]/dt| em t = 0

    Três motivos para esse recorte:

    * a velocidade inicial é, por definição, medida com pouca conversão, onde a
      concentração dos demais reagentes ainda não mudou;
    * a razão (c1 - c0)/dt subestima v0 porque a curva já se encurvou no
      primeiro intervalo, e a parábola corrige essa curvatura;
    * o ruído do simulador é proporcional à concentração, então cada ponto é
      ponderado por 1/c² — mínimos quadrados para erro relativo constante. Com
      pesos iguais, 1 % de ruído desloca v0 entre 10 % e 30 %, e essa oscilação
      domina o k calculado a partir dele.

    Com Δt muito grande, o primeiro ponto já passa de 20 %: nesse caso usam-se
    os 5 primeiros pontos disponíveis e o valor fica subestimado (o app avisa).
    """
    if len(tempos) < 2:
        raise ValueError("são necessários pelo menos 2 pontos")
    if len(set(tempos)) != len(tempos):
        raise ValueError("há tempos repetidos")

    c0 = concentracoes[0]
    n = 1
    for i in range(1, min(len(tempos), maximo + 1)):
        if c0 > 0 and abs(concentracoes[i] - c0) / abs(c0) <= conversao_max:
            n = i + 1
        else:
            break
    n = min(len(tempos), max(n, minimo_pontos))
    if n > maximo:
        n = maximo

    xs = tempos[:n]
    ys = concentracoes[:n]
    if len(set(xs)) < n:
        raise ValueError("há tempos repetidos")
    if n >= 3:
        # Mínimos quadrados ponderados por 1/c²: o ruído do simulador é
        # proporcional à concentração (erro relativo constante). Com pesos
        # iguais, 1 % de ruído deslocaria v0 entre 10 % e 30 %.
        pesos = [1.0 / (c * c) if c > 0 else 0.0 for c in ys]
        if not any(pesos):
            pesos = [1.0] * n
        s = [sum(w * x ** k for x, w in zip(xs, pesos)) for k in range(5)]
        t = [sum(w * (x ** k) * y for x, y, w in zip(xs, ys, pesos))
             for k in range(3)]
        _, c1, _ = _resolver3([[s[0], s[1], s[2]],
                               [s[1], s[2], s[3]],
                               [s[2], s[3], s[4]]], t)
        return abs(c1)
    a, _, _ = regressao_linear(xs, ys)
    return abs(a)


# ---------------------------------------------------------------------------
# 4. TRATAMENTO DE DADOS
# ---------------------------------------------------------------------------

def metodo_integral(tempos, concentracoes):
    """Testa as ordens 0, 1 e 2 e devolve o ajuste de cada uma.

    A ordem correta é a que lineariza os dados, isto é, a de maior r2.
    Devolve (lista_de_ajustes, melhor_ajuste).
    """
    if len(tempos) < 3:
        raise ValueError("informe pelo menos 3 medidas de tempo e concentração")
    ajustes = []
    for ordem in (0, 1, 2):
        try:
            ys = transformar(concentracoes, ordem)
            a, b, r2 = regressao_linear(tempos, ys)
            ajustes.append({"ordem": ordem, "a": a, "b": b, "r2": r2})
        except ValueError as erro:
            ajustes.append({"ordem": ordem, "erro": str(erro)})
    validos = [aj for aj in ajustes if "erro" not in aj]
    if not validos:
        raise ValueError("não foi possível ajustar os dados informados")
    validos.sort(key=lambda aj: aj["r2"], reverse=True)
    return ajustes, validos[0]


def analisar_serie(experimentos):
    """Método das velocidades iniciais: log v0 contra log [J]0.

    Para cada reagente isolado, o coeficiente angular do gráfico log10(v0) x
    log10([J]0) é a ordem de reação em relação a esse reagente.
    """
    grupos = {}
    for exp in experimentos:
        grupos.setdefault(exp["isolado"], []).append(exp)

    resultados = {}
    for especie in ESPECIES:
        lista = grupos.get(especie, [])
        if len(lista) < 2:
            resultados[especie] = {
                "erro": "faltam experimentos (mínimo 2; ideal 3 ou mais)",
                "n": len(lista),
            }
            continue
        xs, ys = [], []
        for exp in lista:
            if exp["c0"] > 0 and exp["v0"] > 0:
                xs.append(math.log10(exp["c0"]))
                ys.append(math.log10(exp["v0"]))
        if len(xs) < 2:
            resultados[especie] = {"erro": "dados insuficientes", "n": len(lista)}
            continue
        a, b, r2 = regressao_linear(xs, ys)
        resultados[especie] = {"ordem": a, "coef": b, "r2": r2, "n": len(xs),
                               "pontos": list(zip(xs, ys))}
    return resultados


def calcular_k(experimentos, ordens):
    """k de cada experimento a partir de v0 = k . [BrO3-]^p . [Br-]^q . [H+]^r.

    v0 é a velocidade de CONSUMO da espécie isolada, não a velocidade da
    reação: d[J]/dt = -nu . v. Por isso cada valor é dividido pelo coeficiente
    estequiométrico de J — 6 para H+, 5 para Br-, 1 para BrO3-. Sem essa
    divisão k sai multiplicado por esse coeficiente (6x alto num experimento
    com H+ isolado), e a média de uma série que mistura os três reagentes fica
    sem significado.
    """
    valores = []
    for exp in experimentos:
        conc = exp["concentracoes"]
        nu = exp.get("nu")
        if not nu:
            info = ESPECIES.get(exp.get("isolado") or "")
            if info is None:
                raise ValueError(
                    "o experimento %r não informa qual reagente foi isolado; "
                    "sem isso não dá para converter v0 na velocidade da reação"
                    % exp.get("nome", "sem nome"))
            nu = info["nu"]
        denominador = nu
        for especie, expoente in ordens.items():
            denominador *= conc[especie] ** expoente
        if denominador <= 0:
            continue
        valores.append(exp["v0"] / denominador)
    if not valores:
        return None
    media = sum(valores) / len(valores)
    if len(valores) > 1:
        variancia = sum((v - media) ** 2 for v in valores) / (len(valores) - 1)
        desvio = math.sqrt(variancia)
    else:
        desvio = 0.0
    return {"media": media, "desvio": desvio, "valores": valores}


# ---------------------------------------------------------------------------
# 5. INTERFACE GRÁFICA
# ---------------------------------------------------------------------------

try:
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    TK_DISPONIVEL = True
except Exception:                                        # pragma: no cover
    tk = None
    TK_DISPONIVEL = False

if TK_DISPONIVEL:

    COR_PONTO = "#1565c0"
    COR_AJUSTE = "#d62f2f"
    COR_EIXO = "#5f6368"
    COR_GRADE = "#e8eaed"
    COR_FUNDO = "#ffffff"

    FONTE = ("Helvetica", 10)
    FONTE_MENOR = ("Helvetica", 9)
    FONTE_TITULO = ("Helvetica", 12, "bold")
    FONTE_SECAO = ("Helvetica", 10, "bold")
    FONTE_MONO = ("Courier", 9)

    class Grafico(tk.Canvas):
        """Gráfico cartesiano simples desenhado diretamente no Canvas.

        Não depende de matplotlib. Redesenha-se sozinho quando a janela muda
        de tamanho, porque guarda o último pedido de desenho.
        """

        def __init__(self, master, **kw):
            kw.setdefault("background", COR_FUNDO)
            kw.setdefault("highlightthickness", 1)
            kw.setdefault("highlightbackground", "#dadce0")
            super().__init__(master, **kw)
            self._pedido = None
            self.bind("<Configure>", self._ao_redimensionar)

        # -- API -----------------------------------------------------------
        def mostrar(self, titulo, rotulo_x, rotulo_y, series):
            """series: lista de dicts {nome, cor, pontos, linha}."""
            self._pedido = (titulo, rotulo_x, rotulo_y, series)
            self._desenhar()

        def limpar(self):
            self._pedido = None
            self.delete("all")

        # -- desenho -------------------------------------------------------
        def _ao_redimensionar(self, _evento=None):
            if self._pedido is not None:
                self._desenhar()

        def _desenhar(self):
            self.delete("all")
            titulo, rotulo_x, rotulo_y, series = self._pedido
            largura = max(self.winfo_width(), 200)
            altura = max(self.winfo_height(), 160)

            pontos = []
            for s in series:
                for (x, y) in s.get("pontos") or []:
                    if math.isfinite(x) and math.isfinite(y):
                        pontos.append((x, y))

            self.create_text(largura / 2.0, 14, text=titulo,
                             font=FONTE_SECAO, fill="#202124")

            if not pontos:
                self.create_text(largura / 2.0, altura / 2.0,
                                 text="sem dados para mostrar",
                                 font=FONTE, fill=COR_EIXO)
                return

            esq, dir_, topo, base = 74.0, largura - 18.0, 34.0, altura - 46.0
            if dir_ - esq < 40 or base - topo < 40:
                return

            xs = [p[0] for p in pontos]
            ys = [p[1] for p in pontos]
            marcas_x = ticks_agradaveis(min(xs), max(xs))
            marcas_y = ticks_agradaveis(min(ys), max(ys))
            x0, x1 = marcas_x[0], marcas_x[-1]
            y0, y1 = marcas_y[0], marcas_y[-1]
            if x1 == x0:
                x1 = x0 + 1
            if y1 == y0:
                y1 = y0 + 1

            def px(valor):
                return esq + (valor - x0) * (dir_ - esq) / (x1 - x0)

            def py(valor):
                return base - (valor - y0) * (base - topo) / (y1 - y0)

            # grade
            for marca in marcas_y:
                y = py(marca)
                self.create_line(esq, y, dir_, y, fill=COR_GRADE)
            for marca in marcas_x:
                x = px(marca)
                self.create_line(x, topo, x, base, fill=COR_GRADE)

            # moldura
            self.create_rectangle(esq, topo, dir_, base, outline="#bdc1c6")

            # marcas e rótulos
            for marca in marcas_y:
                y = py(marca)
                self.create_line(esq - 4, y, esq, y, fill=COR_EIXO)
                self.create_text(esq - 7, y, text=formatar_eixo(marca, marcas_y),
                                 anchor="e", font=FONTE_MENOR, fill=COR_EIXO)
            for marca in marcas_x:
                x = px(marca)
                self.create_line(x, base, x, base + 4, fill=COR_EIXO)
                self.create_text(x, base + 7, text=formatar_eixo(marca, marcas_x),
                                 anchor="n", font=FONTE_MENOR, fill=COR_EIXO)

            self.create_text((esq + dir_) / 2.0, altura - 10, text=rotulo_x,
                             anchor="s", font=FONTE_MENOR, fill="#202124")
            self.create_text(14, (topo + base) / 2.0, text=rotulo_y,
                             anchor="s", angle=90, font=FONTE_MENOR, fill="#202124")

            # séries
            legenda_y = 30
            for s in series:
                cor = s.get("cor", COR_PONTO)
                dados = [(x, y) for (x, y) in (s.get("pontos") or [])
                         if math.isfinite(x) and math.isfinite(y)]
                if not dados:
                    continue
                if s.get("linha"):
                    ordenados = sorted(dados)
                    coords = []
                    for (x, y) in ordenados:
                        coords.extend([px(x), py(y)])
                    if len(coords) >= 4:
                        self.create_line(*coords, fill=cor, width=2)
                else:
                    for (x, y) in dados:
                        cx, cy = px(x), py(y)
                        if esq - 2 <= cx <= dir_ + 2 and topo - 2 <= cy <= base + 2:
                            self.create_oval(cx - 3, cy - 3, cx + 3, cy + 3,
                                             fill=cor, outline=cor)
                if s.get("nome"):
                    self.create_rectangle(dir_ - 108, legenda_y - 4,
                                          dir_ - 98, legenda_y + 4,
                                          fill=cor, outline=cor)
                    self.create_text(dir_ - 94, legenda_y, text=s["nome"],
                                     anchor="w", font=FONTE_MENOR, fill="#202124")
                    legenda_y += 15

    class Aplicativo(tk.Tk):
        """Janela principal, organizada nas cinco etapas do experimento."""

        def __init__(self):
            super().__init__()
            self.title("Simulação de Cinética Química  —  BrO3- / Br- / H+")
            self.geometry("1150x740")
            self.minsize(940, 620)
            self.configure(background="#f5f6f7")

            estilo = ttk.Style(self)
            for tema in ("clam", "default"):
                try:
                    estilo.theme_use(tema)
                    break
                except tk.TclError:
                    continue
            estilo.configure("TNotebook.Tab", padding=(14, 7))
            estilo.configure("Titulo.TLabel", font=("Helvetica", 13, "bold"))
            estilo.configure("Dica.TLabel", font=FONTE_MENOR, foreground="#5f6368")
            estilo.configure("Aviso.TLabel", font=FONTE_MENOR, foreground="#b3261e")
            estilo.configure("Ok.TLabel", font=FONTE_MENOR, foreground="#1b5e20")

            # estado compartilhado entre as abas
            self.dados = []            # [(t, [J]), ...] da última simulação
            self.meta = None           # condições da última simulação
            self.analise = None        # resultado do último ajuste integral
            self.experimentos = []     # série usada no método das velocidades

            self._montar_abas()

        # ------------------------------------------------------------------
        # construção da interface
        # ------------------------------------------------------------------
        def _montar_abas(self):
            self.nb = ttk.Notebook(self)
            self.nb.pack(fill="both", expand=True, padx=10, pady=10)

            self.aba_intro = ttk.Frame(self.nb, padding=16)
            self.aba_sim = ttk.Frame(self.nb, padding=12)
            self.aba_int = ttk.Frame(self.nb, padding=12)
            self.aba_v0 = ttk.Frame(self.nb, padding=12)
            self.aba_lei = ttk.Frame(self.nb, padding=12)

            self.nb.add(self.aba_intro, text="1. Introdução")
            self.nb.add(self.aba_sim, text="2. Simulação")
            self.nb.add(self.aba_int, text="3. Método integral")
            self.nb.add(self.aba_v0, text="4. Velocidades iniciais")
            self.nb.add(self.aba_lei, text="5. Lei de velocidade")

            self._montar_intro()
            self._montar_simulacao()
            self._montar_integral()
            self._montar_velocidades()
            self._montar_lei()

        # -- aba 1 ---------------------------------------------------------
        def _montar_intro(self):
            texto = tk.Text(self.aba_intro, wrap="word", font=FONTE,
                            relief="flat", background="#ffffff", padx=18, pady=16,
                            borderwidth=1)
            barra = ttk.Scrollbar(self.aba_intro, orient="vertical",
                                  command=texto.yview)
            texto.configure(yscrollcommand=barra.set)
            texto.pack(side="left", fill="both", expand=True)
            barra.pack(side="right", fill="y")

            texto.tag_configure("titulo", font=("Helvetica", 15, "bold"),
                                foreground="#0d47a1", spacing3=8)
            texto.tag_configure("secao", font=("Helvetica", 11, "bold"),
                                spacing1=12, spacing3=4)
            texto.tag_configure("corpo", spacing1=2, spacing3=6, lmargin1=6,
                                lmargin2=6)
            texto.tag_configure("formula", font=("Courier", 10),
                                background="#f1f3f4", lmargin1=18, lmargin2=18,
                                spacing1=6, spacing3=6)

            t = texto
            t.insert("end", "Simulação de Cinética Química\n", "titulo")
            t.insert("end", "Experimento virtual: bromato + brometo + ácido\n\n",
                     "corpo")
            t.insert("end", "Reação estudada\n", "secao")
            t.insert("end", REACAO + "\n", "formula")
            t.insert("end",
                     "O bromato oxida o brometo a bromo em meio ácido. A cor "
                     "amarela do bromo formado permite acompanhar o avanço da "
                     "reação experimentalmente; aqui o avanço é simulado.\n", "corpo")

            t.insert("end", "O que você deve descobrir\n", "secao")
            t.insert("end",
                     "A lei de velocidade da reação tem a forma\n", "corpo")
            t.insert("end",
                     "v = k . [BrO3-]^p . [Br-]^q . [H+]^r\n", "formula")
            t.insert("end",
                     "Nenhuma das ordens p, q e r é informada: elas devem ser "
                     "determinadas a partir dos dados, e k também. No fim, "
                     "compare sua proposta com o gabarito na aba 5.\n", "corpo")

            t.insert("end", "Os dois métodos usados\n", "secao")
            t.insert("end",
                     "1) Método do isolamento (método integral). Coloca-se um "
                     "reagente em grande excesso dos demais, de modo que só a "
                     "concentração dele varie de forma significativa. A "
                     "equação de velocidade se reduz a uma forma de primeira "
                     "ordem aparente e as formas integradas competem:\n", "corpo")
            t.insert("end",
                     "n = 0:  [J] = [J]0 - nu.k_obs.t        (reta em [J] x t)\n"
                     "n = 1:  ln[J] = ln[J]0 - nu.k_obs.t    (reta em ln[J] x t)\n"
                     "n = 2:  1/[J] = 1/[J]0 + nu.k_obs.t    (reta em 1/[J] x t)\n",
                     "formula")
            t.insert("end",
                     "A ordem correta é a que lineariza os dados, ou seja, a de "
                     "maior coeficiente de determinação (r2).\n", "corpo")
            t.insert("end",
                     "2) Método das velocidades iniciais. Repete-se o "
                     "experimento variando a concentração inicial do reagente "
                     "isolado e mede-se a velocidade inicial. Em escala "
                     "logarítmica:\n", "corpo")
            t.insert("end",
                     "log v0 = log k' + n . log [J]0\n"
                     "o coeficiente angular do gráfico log v0 x log [J]0 É a "
                     "ordem n.\n", "formula")

            t.insert("end", "Regra de ouro do isolamento\n", "secao")
            t.insert("end",
                     "O reagente isolado deve estar de 50 a 100 vezes mais "
                     "diluído que os demais (o programa aceita a partir de 20x, "
                     "avisando). Se essa condição não for respeitada, as "
                     "concentrações dos outros variam durante o experimento e a "
                     "ordem obtida sai errada — é justamente aí que se aprende "
                     "a diferença entre uma boa e uma má escolha de condições.\n",
                     "corpo")

            t.insert("end", "Como usar o programa\n", "secao")
            t.insert("end",
                     "Passo 1 (aba 2). Escolha o reagente isolado, preencha as "
                     "três concentrações iniciais em mol/L, o intervalo entre "
                     "medidas e o tempo total, em segundos, e o nível de erro "
                     "experimental. Use vírgula para os decimais.\n"
                     "Passo 2. Clique em “Simular”. Veja a tabela e o gráfico, "
                     "e leia os avisos sobre a qualidade do experimento.\n"
                     "Passo 3 (aba 3). Clique em “Enviar para o método "
                     "integral” e depois em “Analisar”: o programa ajusta as "
                     "três ordens e diz qual lineariza.\n"
                     "Passo 4. Clique em “Adicionar à série” para guardar o v0 "
                     "desse experimento.\n"
                     "Passo 5. Repita com outras concentrações do mesmo "
                     "reagente (no mínimo 3 valores) e depois mude o reagente "
                     "isolado e repita tudo — são necessárias três séries.\n"
                     "Passo 6 (aba 4 e aba 5). Veja as ordens obtidas, informe "
                     "sua proposta de lei de velocidade e confira.\n", "corpo")

            t.insert("end", "Referência\n", "secao")
            t.insert("end",
                     "FARIA, L. M. de L.; GOMES, M. J. C. Guia didático do "
                     "recurso educacional aberto “Simulação de Cinética "
                     "Química”. Curitiba: UTFPR, 2021. Programa de Apoio ao "
                     "Desenvolvimento de Recursos Educacionais Abertos "
                     "(Edital 46/2020 – DIRGRAD).\n", "corpo")
            t.insert("end",
                     "Versão em Python com tratamento de dados integrado; "
                     "modelo cinético idêntico ao do simulador original "
                     "(k = 2,025 L3.mol-3.s-1, ordens 1, 1 e 2).\n", "corpo")

            t.configure(state="disabled")

        # -- aba 2 ---------------------------------------------------------
        def _montar_simulacao(self):
            aba = self.aba_sim
            aba.columnconfigure(1, weight=1)
            aba.rowconfigure(0, weight=1)

            form = ttk.LabelFrame(aba, text=" Condições iniciais ", padding=12)
            form.grid(row=0, column=0, sticky="nsw", padx=(0, 12))

            ttk.Label(form, text="Reagente isolado", font=FONTE_SECAO).grid(
                row=0, column=0, columnspan=2, sticky="w")
            self.var_isolado = tk.StringVar(value="H+")
            linha = 1
            for especie in ORDEM_EXIBICAO:
                ttk.Radiobutton(form, text=rotulo(especie),
                                value=especie, variable=self.var_isolado,
                                command=self._atualizar_dica_isolamento).grid(
                    row=linha, column=0, columnspan=2, sticky="w", pady=1)
                linha += 1

            ttk.Separator(form, orient="horizontal").grid(
                row=linha, column=0, columnspan=2, sticky="ew", pady=8)
            linha += 1

            ttk.Label(form, text="Concentrações iniciais (mol/L)",
                      font=FONTE_SECAO).grid(row=linha, column=0, columnspan=2,
                                             sticky="w")
            linha += 1
            self.entradas_conc = {}
            padroes = concentracoes_iniciais()
            for especie in ORDEM_EXIBICAO:
                ttk.Label(form, text=rotulo(especie)).grid(row=linha, column=0,
                                                           sticky="w", pady=2)
                var = tk.StringVar(value=("%g" % padroes[especie]).replace(".", ","))
                ttk.Entry(form, textvariable=var, width=12).grid(
                    row=linha, column=1, sticky="w", pady=2)
                self.entradas_conc[especie] = var
                linha += 1

            self.rotulo_dica = ttk.Label(form, text="", style="Dica.TLabel",
                                         wraplength=250, justify="left")
            self.rotulo_dica.grid(row=linha, column=0, columnspan=2,
                                  sticky="w", pady=(6, 0))
            linha += 1

            ttk.Separator(form, orient="horizontal").grid(
                row=linha, column=0, columnspan=2, sticky="ew", pady=8)
            linha += 1

            ttk.Label(form, text="Tempo", font=FONTE_SECAO).grid(
                row=linha, column=0, columnspan=2, sticky="w")
            linha += 1
            ttk.Label(form, text="Intervalo (s)").grid(row=linha, column=0,
                                                       sticky="w", pady=2)
            self.var_dt = tk.StringVar(value="5")
            ttk.Entry(form, textvariable=self.var_dt, width=12).grid(
                row=linha, column=1, sticky="w", pady=2)
            linha += 1
            ttk.Label(form, text="Tempo total (s)").grid(row=linha, column=0,
                                                         sticky="w", pady=2)
            self.var_tt = tk.StringVar(value="100")
            ttk.Entry(form, textvariable=self.var_tt, width=12).grid(
                row=linha, column=1, sticky="w", pady=2)
            linha += 1

            ttk.Label(form, text="Erro experimental").grid(
                row=linha, column=0, sticky="w", pady=(8, 2))
            self.var_erro = tk.StringVar(value="1 %")
            ttk.Combobox(form, textvariable=self.var_erro, width=10,
                         state="readonly",
                         values=["0 %", "1 %", "10 %", "50 %"]).grid(
                row=linha, column=1, sticky="w", pady=(8, 2))
            linha += 1

            ttk.Label(form, text="Nome do experimento").grid(
                row=linha, column=0, sticky="w", pady=2)
            self.var_nome = tk.StringVar(value="")
            ttk.Entry(form, textvariable=self.var_nome, width=12).grid(
                row=linha, column=1, sticky="w", pady=2)
            linha += 1

            botoes = ttk.Frame(form)
            botoes.grid(row=linha, column=0, columnspan=2, sticky="ew", pady=(12, 0))
            ttk.Button(botoes, text="Simular", command=self.acao_simular).pack(
                fill="x", pady=2)
            ttk.Button(botoes, text="Enviar para o método integral",
                       command=self.acao_enviar).pack(fill="x", pady=2)
            ttk.Button(botoes, text="Exportar dados (CSV)",
                       command=self.acao_exportar_csv).pack(fill="x", pady=2)
            ttk.Button(botoes, text="Limpar", command=self.acao_limpar_sim).pack(
                fill="x", pady=2)

            # --- lado direito
            direita = ttk.Frame(aba)
            direita.grid(row=0, column=1, sticky="nsew")
            direita.columnconfigure(0, weight=1)
            direita.rowconfigure(1, weight=3)
            direita.rowconfigure(3, weight=5)

            self.rotulo_resumo = ttk.Label(direita, text="Nenhuma simulação ainda.",
                                           style="Dica.TLabel", wraplength=640,
                                           justify="left")
            self.rotulo_resumo.grid(row=0, column=0, columnspan=2, sticky="w",
                                    pady=(0, 6))

            quadro_tab = ttk.Frame(direita)
            quadro_tab.grid(row=1, column=0, columnspan=2, sticky="nsew")
            quadro_tab.columnconfigure(0, weight=1)
            quadro_tab.rowconfigure(0, weight=1)
            self.tab_dados = ttk.Treeview(quadro_tab, columns=("t", "c"),
                                          show="headings", height=8)
            self.tab_dados.heading("t", text="tempo (s)")
            self.tab_dados.heading("c", text="concentração (mol/L)")
            self.tab_dados.column("t", width=120, anchor="e")
            self.tab_dados.column("c", width=180, anchor="e")
            self.tab_dados.grid(row=0, column=0, sticky="nsew")
            barra = ttk.Scrollbar(quadro_tab, orient="vertical",
                                  command=self.tab_dados.yview)
            self.tab_dados.configure(yscrollcommand=barra.set)
            barra.grid(row=0, column=1, sticky="ns")

            self.graf_sim = Grafico(direita)
            self.graf_sim.grid(row=3, column=0, columnspan=2, sticky="nsew",
                               pady=(10, 0))

            self.rotulo_aviso = ttk.Label(direita, text="", style="Aviso.TLabel",
                                          wraplength=640, justify="left")
            self.rotulo_aviso.grid(row=2, column=0, columnspan=2, sticky="w",
                                   pady=(8, 0))

            self._atualizar_dica_isolamento()

        def _atualizar_dica_isolamento(self):
            especie = self.var_isolado.get()
            self.rotulo_dica.configure(
                text="Deixe %s de 50 a 100x mais diluído que os outros "
                     "reagentes." % rotulo(especie))

        # -- aba 3 ---------------------------------------------------------
        def _montar_integral(self):
            aba = self.aba_int
            aba.columnconfigure(0, weight=2)
            aba.columnconfigure(1, weight=3)
            aba.rowconfigure(0, weight=1)

            esquerda = ttk.Frame(aba)
            esquerda.grid(row=0, column=0, sticky="nsew", padx=(0, 12))
            esquerda.columnconfigure(0, weight=1)
            esquerda.rowconfigure(2, weight=1)

            ttk.Label(esquerda, text="Dados do experimento (t ; concentração)",
                      style="Titulo.TLabel").grid(row=0, column=0, sticky="w")
            ttk.Label(esquerda,
                      text="Um par por linha, separado por ponto e vírgula, "
                           "tabulação ou espaço. Vírgula decimal é aceita.",
                      style="Dica.TLabel", wraplength=380, justify="left").grid(
                row=1, column=0, sticky="w", pady=(2, 6))

            self.texto_dados = tk.Text(esquerda, height=10, width=32,
                                       font=FONTE_MONO, relief="solid",
                                       borderwidth=1, background="#ffffff")
            self.texto_dados.grid(row=2, column=0, sticky="nsew")
            barra = ttk.Scrollbar(esquerda, orient="vertical",
                                  command=self.texto_dados.yview)
            self.texto_dados.configure(yscrollcommand=barra.set)
            barra.grid(row=2, column=1, sticky="ns")

            botoes = ttk.Frame(esquerda)
            botoes.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(8, 0))
            ttk.Button(botoes, text="Analisar", command=self.acao_analisar).pack(
                side="left")
            ttk.Button(botoes, text="Usar última simulação",
                       command=self.acao_enviar).pack(side="left", padx=6)
            ttk.Button(botoes, text="Limpar", command=self._limpar_integral).pack(
                side="left")

            self.rotulo_integral = ttk.Label(esquerda, text="", style="Dica.TLabel",
                                             wraplength=380, justify="left")
            self.rotulo_integral.grid(row=4, column=0, columnspan=2, sticky="w",
                                      pady=(8, 0))

            tabela = ttk.Frame(esquerda)
            tabela.grid(row=5, column=0, columnspan=2, sticky="ew", pady=(8, 0))
            tabela.columnconfigure(0, weight=1)
            self.tab_ajustes = ttk.Treeview(tabela, columns=("ordem", "a", "r2"),
                                            show="headings", height=3)
            self.tab_ajustes.heading("ordem", text="ordem testada")
            self.tab_ajustes.heading("a", text="coef. angular")
            self.tab_ajustes.heading("r2", text="r²")
            self.tab_ajustes.column("ordem", width=110, anchor="center")
            self.tab_ajustes.column("a", width=110, anchor="e")
            self.tab_ajustes.column("r2", width=80, anchor="e")
            self.tab_ajustes.grid(row=0, column=0, sticky="ew")

            self.rotulo_ordem = tk.Label(esquerda, text="", font=("Helvetica", 11,
                                                                  "bold"),
                                         background="#e8f0fe", foreground="#0d47a1",
                                         justify="left", anchor="w", padx=10,
                                         pady=6, wraplength=360)
            self.rotulo_ordem.grid(row=6, column=0, columnspan=2, sticky="ew",
                                   pady=(8, 0))

            ttk.Button(esquerda, text="Adicionar à série de experimentos",
                       command=self.acao_adicionar).grid(
                row=7, column=0, columnspan=2, sticky="ew", pady=(10, 0))

            self.graf_int = Grafico(aba)
            self.graf_int.grid(row=0, column=1, sticky="nsew")

        def _limpar_integral(self):
            self.texto_dados.delete("1.0", "end")
            self.tab_ajustes.delete(*self.tab_ajustes.get_children())
            self.rotulo_ordem.configure(text="")
            self.rotulo_integral.configure(text="")
            self.analise = None
            self.graf_int.limpar()

        # -- aba 4 ---------------------------------------------------------
        def _montar_velocidades(self):
            aba = self.aba_v0
            aba.columnconfigure(0, weight=2)
            aba.columnconfigure(1, weight=3)
            aba.rowconfigure(1, weight=3)
            aba.rowconfigure(2, weight=1)

            ttk.Label(aba, text="Série de experimentos", style="Titulo.TLabel").grid(
                row=0, column=0, sticky="w")
            ttk.Label(aba,
                      text="Cada experimento guardado traz o reagente isolado, "
                           "sua concentração inicial e a velocidade inicial "
                           "medida.",
                      style="Dica.TLabel", wraplength=420, justify="left").grid(
                row=0, column=1, sticky="w")

            quadro = ttk.Frame(aba)
            quadro.grid(row=1, column=0, sticky="nsew", padx=(0, 12))
            quadro.columnconfigure(0, weight=1)
            quadro.rowconfigure(0, weight=1)
            self.tab_exp = ttk.Treeview(quadro,
                                        columns=("nome", "isolado", "c0", "v0"),
                                        show="headings", height=8)
            for coluna, texto, largura in (("nome", "experimento", 140),
                                           ("isolado", "isolado", 90),
                                           ("c0", "[J]0 (mol/L)", 100),
                                           ("v0", "v0 (mol/L.s)", 110)):
                self.tab_exp.heading(coluna, text=texto)
                self.tab_exp.column(coluna, width=largura)
            self.tab_exp.grid(row=0, column=0, sticky="nsew")
            barra = ttk.Scrollbar(quadro, orient="vertical",
                                  command=self.tab_exp.yview)
            self.tab_exp.configure(yscrollcommand=barra.set)
            barra.grid(row=0, column=1, sticky="ns")

            botoes = ttk.Frame(aba)
            botoes.grid(row=3, column=0, sticky="ew", pady=(8, 0))
            ttk.Button(botoes, text="Analisar ordens",
                       command=self.acao_analisar_serie).pack(side="left")
            ttk.Button(botoes, text="Remover selecionado",
                       command=self.acao_remover).pack(side="left", padx=6)
            ttk.Button(botoes, text="Limpar série",
                       command=self.acao_limpar_serie).pack(side="left")

            self.tab_ordens = ttk.Treeview(aba,
                                           columns=("esp", "n", "ordem", "r2"),
                                           show="headings", height=3)
            for coluna, texto, largura in (("esp", "reagente", 150),
                                           ("n", "experimentos", 95),
                                           ("ordem", "ordem estimada", 110),
                                           ("r2", "r²", 70)):
                self.tab_ordens.heading(coluna, text=texto)
                self.tab_ordens.column(coluna, width=largura)
            self.tab_ordens.grid(row=2, column=0, sticky="ew", padx=(0, 12),
                                 pady=(8, 0))

            self.graf_v0 = Grafico(aba)
            self.graf_v0.grid(row=1, column=1, rowspan=3, sticky="nsew")

        # -- aba 5 ---------------------------------------------------------
        def _montar_lei(self):
            aba = self.aba_lei
            aba.columnconfigure(0, weight=1)
            aba.rowconfigure(2, weight=1)

            topo = ttk.LabelFrame(aba, text=" Sua proposta de lei de velocidade ",
                                  padding=14)
            topo.grid(row=0, column=0, sticky="ew")
            for i in range(6):
                topo.columnconfigure(i, weight=1)

            ttk.Label(topo, text="v = k . [BrO3-]", font=("Helvetica", 12)).grid(
                row=0, column=0, sticky="e")
            self.var_ord_br = tk.StringVar(value="1")
            ttk.Entry(topo, textvariable=self.var_ord_br, width=5,
                      justify="center").grid(row=0, column=1, padx=4)
            ttk.Label(topo, text=". [Br-]", font=("Helvetica", 12)).grid(
                row=0, column=2, sticky="e")
            self.var_ord_brometo = tk.StringVar(value="1")
            ttk.Entry(topo, textvariable=self.var_ord_brometo, width=5,
                      justify="center").grid(row=0, column=3, padx=4)
            ttk.Label(topo, text=". [H+]", font=("Helvetica", 12)).grid(
                row=0, column=4, sticky="e")
            self.var_ord_h = tk.StringVar(value="1")
            ttk.Entry(topo, textvariable=self.var_ord_h, width=5,
                      justify="center").grid(row=0, column=5, padx=4)

            ttk.Button(topo, text="Conferir e calcular k",
                       command=self.acao_conferir).grid(row=1, column=0,
                                                        columnspan=6, sticky="ew",
                                                        pady=(14, 0))

            self.rotulo_veredito = tk.Label(aba, text="", font=("Helvetica", 11),
                                            background="#f1f3f4", foreground="#202124",
                                            justify="left", anchor="nw", padx=14,
                                            pady=12, wraplength=900)
            self.rotulo_veredito.grid(row=1, column=0, sticky="ew", pady=(12, 0))

            self.texto_relatorio = tk.Text(aba, height=10, font=FONTE_MONO,
                                           relief="solid", borderwidth=1,
                                           background="#ffffff", wrap="none")
            self.texto_relatorio.grid(row=2, column=0, sticky="nsew", pady=(10, 0))
            self.texto_relatorio.insert(
                "end", "Clique em “Conferir e calcular k” para gerar o resumo "
                       "do seu estudo.\n")

            barra = ttk.Frame(aba)
            barra.grid(row=3, column=0, sticky="ew", pady=(8, 0))
            ttk.Button(barra, text="Salvar relatório (.txt)",
                       command=self.acao_salvar).pack(side="left")
            ttk.Label(barra,
                      text="O relatório reúne tabelas, ajustes, ordens e o valor "
                           "de k — bom anexo para entregar.",
                      style="Dica.TLabel").pack(side="left", padx=10)

        # ------------------------------------------------------------------
        # ações
        # ------------------------------------------------------------------
        def _ler_concentracoes(self):
            valores = {}
            for especie, var in self.entradas_conc.items():
                try:
                    valores[especie] = numero(var.get())
                except ValueError:
                    raise ValueError("preencha a concentração de %s com um número "
                                     "(use vírgula para decimais)" % rotulo(especie))
            return valores

        def acao_simular(self):
            try:
                self._simular()
            except Exception as erro:                     # noqa: BLE001
                messagebox.showerror("Não foi possível simular", str(erro))

        def _simular(self):
            concentracoes = self._ler_concentracoes()
            isolado = self.var_isolado.get()
            dt = numero(self.var_dt.get())
            t_total = numero(self.var_tt.get())
            erro_pct = numero(self.var_erro.get().replace("%", ""), 0.0)

            avisos = validar_isolamento(concentracoes, isolado)
            linhas, meta = gerar_dados(concentracoes, isolado, dt, t_total,
                                       erro_pct, self.var_nome.get().strip())

            self.dados = linhas
            self.meta = meta

            self.tab_dados.delete(*self.tab_dados.get_children())
            for t, c in linhas:
                self.tab_dados.insert(
                    "", "end",
                    values=(("%g" % t).replace(".", ","),
                            ("%.6f" % c).replace(".", ",")))

            conv = conversao_inicial(linhas)
            resumo = ("%s  |  %s isolado  |  k_obs = %.4g s⁻¹  |  %d medidas"
                      % (meta["nome"], rotulo(isolado), meta["k_obs"], len(linhas)))
            self.rotulo_resumo.configure(text=resumo)

            mensagens = list(avisos)
            if conv > 20:
                mensagens.append(
                    "Consumo de %.0f %% no primeiro intervalo: para o método das "
                    "velocidades iniciais use Δt bem menor (1 s ou 2 s)." % conv)
            elif conv > 10:
                mensagens.append(
                    "Consumo de %.0f %% no primeiro intervalo: aceitável, mas um "
                    "Δt menor melhora a velocidade inicial." % conv)
            if erro_pct >= 50:
                mensagens.append("Erro de 50 %% é propositalmente alto: os "
                                 "resultados devem sair bem espalhados.")
            self.rotulo_aviso.configure(text="\n".join(mensagens))

            self.graf_sim.mostrar(
                "Concentração de %s ao longo do tempo" % rotulo(isolado),
                "tempo (s)", "concentração (mol/L)",
                [{"nome": rotulo(isolado), "cor": COR_PONTO,
                  "pontos": list(linhas), "linha": False}])

        def acao_enviar(self):
            if not self.dados or not self.meta:
                messagebox.showinfo("Sem dados",
                                    "Faça uma simulação primeiro (aba 2).")
                return
            linhas = [("%g;%s" % (t, ("%.6f" % c).replace(".", ",")))
                      for t, c in self.dados]
            self.texto_dados.delete("1.0", "end")
            self.texto_dados.insert("1.0", "\n".join(linhas))
            self.nb.select(self.aba_int)
            self.rotulo_integral.configure(
                text="Dados de “%s” carregados. Clique em Analisar."
                     % self.meta["nome"])

        def acao_exportar_csv(self):
            if not self.dados:
                messagebox.showinfo("Sem dados",
                                    "Faça uma simulação primeiro (aba 2).")
                return
            caminho = filedialog.asksaveasfilename(
                title="Salvar dados da simulação",
                defaultextension=".csv",
                initialfile="dados_cinetica.csv",
                filetypes=[("CSV", "*.csv"), ("Todos os arquivos", "*.*")])
            if not caminho:
                return
            try:
                with open(caminho, "w", encoding="utf-8", newline="") as arquivo:
                    arquivo.write("tempo_s;concentracao_mol_L\n")
                    for t, c in self.dados:
                        arquivo.write("%.6g;%.6f\n" % (t, c))
                messagebox.showinfo("Dados salvos", "Arquivo gravado em:\n" + caminho)
            except OSError as erro:
                messagebox.showerror("Falha ao salvar", str(erro))

        def acao_limpar_sim(self):
            self.dados = []
            self.meta = None
            self.tab_dados.delete(*self.tab_dados.get_children())
            self.rotulo_resumo.configure(text="Nenhuma simulação ainda.")
            self.rotulo_aviso.configure(text="")
            self.graf_sim.limpar()

        def _ler_dados_digitados(self):
            texto = self.texto_dados.get("1.0", "end")
            tempos, concentracoes = [], []
            for linha in texto.splitlines():
                linha = linha.strip()
                if not linha or linha.startswith("#"):
                    continue
                if ";" in linha:
                    partes = linha.split(";")
                else:
                    partes = linha.replace("\t", " ").split()
                if len(partes) < 2:
                    continue
                try:
                    tempos.append(numero(partes[0]))
                    concentracoes.append(numero(partes[1]))
                except ValueError:
                    continue
            return tempos, concentracoes

        def acao_analisar(self):
            try:
                self._analisar()
            except Exception as erro:                     # noqa: BLE001
                messagebox.showerror("Não foi possível analisar", str(erro))

        def _analisar(self):
            tempos, concentracoes = self._ler_dados_digitados()
            ajustes, melhor = metodo_integral(tempos, concentracoes)
            v0 = velocidade_inicial(tempos, concentracoes)

            self.tab_ajustes.delete(*self.tab_ajustes.get_children())
            nomes = {0: "n = 0   [J] x t", 1: "n = 1   ln[J] x t",
                     2: "n = 2   1/[J] x t"}
            for ajuste in ajustes:
                if "erro" in ajuste:
                    self.tab_ajustes.insert("", "end",
                                            values=(nomes[ajuste["ordem"]], "—", "—"))
                else:
                    marca = "  ←" if ajuste is melhor else ""
                    self.tab_ajustes.insert(
                        "", "end",
                        values=(nomes[ajuste["ordem"]] + marca,
                                ("%.5g" % ajuste["a"]).replace(".", ","),
                                ("%.5f" % ajuste["r2"]).replace(".", ",")))

            self.rotulo_ordem.configure(
                text="Ordem indicada: n = %d   (r² = %.4f)\nO ajuste que "
                     "lineariza é o da ordem verdadeira."
                     % (melhor["ordem"], melhor["r2"]))

            ys = transformar(concentracoes, melhor["ordem"])
            a, b = melhor["a"], melhor["b"]
            reta = [(tempos[0], a * tempos[0] + b), (tempos[-1], a * tempos[-1] + b)]
            self.graf_int.mostrar(
                "Forma integrada da ordem %d" % melhor["ordem"],
                "tempo (s)", "variável linearizada",
                [{"nome": "dados", "cor": COR_PONTO, "pontos": list(zip(tempos, ys)),
                  "linha": False},
                 {"nome": "ajuste", "cor": COR_AJUSTE, "pontos": reta,
                  "linha": True}])

            self.analise = {"tempos": tempos, "concentracoes": concentracoes,
                            "melhor": melhor, "v0": v0, "ajustes": ajustes}

            texto = ("Velocidade inicial de consumo: v0 = %.4g mol/(L.s)"
                     % v0)
            if self.meta and self.meta.get("isolado"):
                texto += "  |  isolado na simulação: %s" % rotulo(self.meta["isolado"])
            self.rotulo_integral.configure(text=texto)

        def acao_adicionar(self):
            if not self.analise:
                messagebox.showinfo("Nada para adicionar",
                                    "Analise um experimento na aba 3 primeiro.")
                return
            if not self.meta:
                messagebox.showinfo(
                    "Falta uma simulação",
                    "Adicione a partir de uma simulação (aba 2), para que o "
                    "programa saiba qual reagente foi isolado e sua concentração.")
                return

            isolado = self.meta["isolado"]
            registro = {
                "nome": self.meta["nome"],
                "isolado": isolado,
                "c0": self.meta["concentracoes"][isolado],
                "v0": self.analise["v0"],
                "concentracoes": dict(self.meta["concentracoes"]),
                "ordem_aparente": self.analise["melhor"]["ordem"],
            }
            self.experimentos.append(registro)
            self._atualizar_tabela_exp()
            self.nb.select(self.aba_v0)

        def _atualizar_tabela_exp(self):
            self.tab_exp.delete(*self.tab_exp.get_children())
            for exp in self.experimentos:
                self.tab_exp.insert("", "end", values=(
                    exp["nome"],
                    rotulo(exp["isolado"]),
                    ("%.5g" % exp["c0"]).replace(".", ","),
                    ("%.4g" % exp["v0"]).replace(".", ",")))

        def acao_remover(self):
            selecionado = self.tab_exp.selection()
            if not selecionado:
                return
            indice = self.tab_exp.index(selecionado[0])
            if 0 <= indice < len(self.experimentos):
                del self.experimentos[indice]
            self._atualizar_tabela_exp()

        def acao_limpar_serie(self):
            if self.experimentos and not messagebox.askyesno(
                    "Limpar série", "Remover todos os experimentos da série?"):
                return
            self.experimentos = []
            self._atualizar_tabela_exp()
            self.tab_ordens.delete(*self.tab_ordens.get_children())
            self.graf_v0.limpar()

        def acao_analisar_serie(self):
            try:
                self._analisar_serie()
            except Exception as erro:                     # noqa: BLE001
                messagebox.showerror("Não foi possível analisar", str(erro))

        def _analisar_serie(self):
            if len(self.experimentos) < 2:
                raise ValueError("adicione pelo menos 2 experimentos à série "
                                 "(o ideal são 3 ou mais por reagente).")
            resultados = analisar_serie(self.experimentos)

            self.tab_ordens.delete(*self.tab_ordens.get_children())
            series = []
            cores = {"BrO3-": COR_PONTO, "Br-": "#188038", "H+": "#a142f4"}
            for especie in ORDEM_EXIBICAO:
                info = resultados[especie]
                if "erro" in info:
                    self.tab_ordens.insert("", "end", values=(
                        rotulo(especie), info.get("n", 0), "—", "—"))
                    continue
                self.tab_ordens.insert("", "end", values=(
                    rotulo(especie), info["n"],
                    ("%.2f" % info["ordem"]).replace(".", ","),
                    ("%.4f" % info["r2"]).replace(".", ",")))
                xs = [p[0] for p in info["pontos"]]
                ys = [p[1] for p in info["pontos"]]
                reta = [(min(xs), info["coef"] + info["ordem"] * min(xs)),
                        (max(xs), info["coef"] + info["ordem"] * max(xs))]
                series.append({"nome": rotulo(especie) + " (n=%.2f)" % info["ordem"],
                               "cor": cores.get(especie, COR_PONTO),
                               "pontos": list(info["pontos"]), "linha": False})
                series.append({"nome": None, "cor": cores.get(especie, COR_PONTO),
                               "pontos": reta, "linha": True})

            self.graf_v0.mostrar(
                "Velocidades iniciais: log v0 contra log [J]0",
                "log10 (concentração inicial)", "log10 (velocidade inicial)",
                series)

        def acao_conferir(self):
            try:
                self._conferir()
            except Exception as erro:                     # noqa: BLE001
                messagebox.showerror("Não foi possível conferir", str(erro))

        def _conferir(self):
            if not self.experimentos:
                raise ValueError("a série está vazia: adicione experimentos nas "
                                 "abas 3 e 4.")
            propostas = {
                "BrO3-": numero(self.var_ord_br.get()),
                "Br-": numero(self.var_ord_brometo.get()),
                "H+": numero(self.var_ord_h.get()),
            }
            verdadeiras = {esp: ESPECIES[esp]["ordem"] for esp in ESPECIES}
            acertos = all(abs(propostas[esp] - verdadeiras[esp]) < 0.01
                          for esp in ESPECIES)

            resultado = calcular_k(self.experimentos, propostas)
            if resultado is None:
                raise ValueError("as ordens informadas anulam o denominador; "
                                 "verifique os valores.")

            global_proposta = sum(propostas.values())
            global_verdadeira = sum(verdadeiras.values())

            linhas = []
            if acertos:
                linhas.append("LEI DE VELOCIDADE CORRETA.")
            else:
                linhas.append("Ainda não é a lei correta — revise as ordens.")
            linhas.append("")
            for esp in ORDEM_EXIBICAO:
                estado = "ok" if abs(propostas[esp] - verdadeiras[esp]) < 0.01 \
                    else "rever"
                linhas.append("%-18s sua ordem: %-4.2g   ordem do modelo: %-4g   %s"
                              % (rotulo(esp), propostas[esp], verdadeiras[esp], estado))
            linhas.append("")
            linhas.append("Ordem global: %.2g (a do modelo: %g)"
                          % (global_proposta, global_verdadeira))
            linhas.append("")
            linhas.append("k = (%.3g ± %.2g) L^3.mol^-3.s^-1  em %d experimentos"
                          % (resultado["media"], resultado["desvio"],
                             len(resultado["valores"])))
            erro_relativo = 100.0 * (resultado["media"] - K_REF) / K_REF
            linhas.append("Valor de referência: %.4g  |  desvio relativo: %.1f %%"
                          % (K_REF, erro_relativo))
            if abs(erro_relativo) > 25:
                linhas.append("")
                linhas.append("Desvio alto: verifique se o reagente isolado "
                              "estava mesmo em excesso dos demais e se os dados "
                              "têm pouca conversão no início.")

            self.rotulo_veredito.configure(
                text="\n".join(linhas),
                background="#e6f4ea" if acertos else "#fce8e6",
                foreground="#1b5e20" if acertos else "#b3261e")

            self._escrever_relatorio(propostas, verdadeiras, resultado)

        def _escrever_relatorio(self, propostas, verdadeiras, resultado):
            linhas = []
            linhas.append("RELATÓRIO — SIMULAÇÃO DE CINÉTICA QUÍMICA")
            linhas.append("Reação: " + REACAO)
            linhas.append("")
            linhas.append("1. EXPERIMENTOS DA SÉRIE")
            linhas.append("%-28s %-20s %10s %14s" % ("experimento", "isolado",
                                                     "[J]0", "v0"))
            for exp in self.experimentos:
                linhas.append("%-28s %-20s %10.5g %14.4g"
                              % (exp["nome"], rotulo(exp["isolado"]),
                                 exp["c0"], exp["v0"]))
            linhas.append("")
            linhas.append("2. ORDENS DETERMINADAS (log v0 x log [J]0)")
            resultados = analisar_serie(self.experimentos)
            for esp in ORDEM_EXIBICAO:
                info = resultados[esp]
                if "erro" in info:
                    linhas.append("   %-20s %s" % (rotulo(esp), info["erro"]))
                else:
                    linhas.append("   %-20s n = %.2f   (r2 = %.4f, %d pontos)"
                                  % (rotulo(esp), info["ordem"], info["r2"],
                                     info["n"]))
            linhas.append("")
            linhas.append("3. LEI DE VELOCIDADE PROPOSTA")
            linhas.append("   v = k . [BrO3-]^%.2g . [Br-]^%.2g . [H+]^%.2g"
                          % (propostas["BrO3-"], propostas["Br-"], propostas["H+"]))
            linhas.append("   ordem global = %.2g" % sum(propostas.values()))
            linhas.append("")
            linhas.append("4. CONSTANTE DE VELOCIDADE")
            linhas.append("   k = v0 / (nu . [BrO3-]^p . [Br-]^q . [H+]^r),")
            linhas.append("   com nu = coeficiente estequiometrico do reagente "
                          "isolado")
            linhas.append("   k = (%.4g +- %.2g) L^3.mol^-3.s^-1"
                          % (resultado["media"], resultado["desvio"]))
            linhas.append("   referencia do modelo: %.4g" % K_REF)
            linhas.append("   desvio relativo: %.1f %%"
                          % (100.0 * (resultado["media"] - K_REF) / K_REF))
            linhas.append("")
            linhas.append("5. CONFERÊNCIA")
            for esp in ORDEM_EXIBICAO:
                linhas.append("   %-20s proposto %-4.2g | modelo %-4g"
                              % (rotulo(esp), propostas[esp], verdadeiras[esp]))
            linhas.append("   resultado: %s"
                          % ("lei correta" if all(
                              abs(propostas[e] - verdadeiras[e]) < 0.01
                              for e in ESPECIES) else "lei incorreta"))

            self.texto_relatorio.delete("1.0", "end")
            self.texto_relatorio.insert("1.0", "\n".join(linhas))

        def acao_salvar(self):
            texto = self.texto_relatorio.get("1.0", "end").strip()
            if not texto or texto.startswith("Clique em"):
                messagebox.showinfo("Nada para salvar",
                                    "Gere o resumo na aba 5 primeiro.")
                return
            caminho = filedialog.asksaveasfilename(
                title="Salvar relatório", defaultextension=".txt",
                initialfile="relatorio_cinetica.txt",
                filetypes=[("Texto", "*.txt"), ("Todos os arquivos", "*.*")])
            if not caminho:
                return
            try:
                with open(caminho, "w", encoding="utf-8") as arquivo:
                    arquivo.write(texto + "\n")
                messagebox.showinfo("Relatório salvo", "Arquivo gravado em:\n" + caminho)
            except OSError as erro:
                messagebox.showerror("Falha ao salvar", str(erro))


# ---------------------------------------------------------------------------
# 6. CHECAGENS DO MODELO (python simulacao_cinetica.py --teste)
# ---------------------------------------------------------------------------

def executar_testes():
    """Verifica o modelo contra as formas integradas e o código original."""
    falhas = [0]

    def checar(nome, condicao, detalhe=""):
        if condicao:
            print("  [ok]    " + nome)
        else:
            falhas[0] += 1
            print("  [FALHA] " + nome + ("  -> " + detalhe if detalhe else ""))

    def relativo(obtido, esperado):
        if esperado == 0:
            return abs(obtido)
        return abs(obtido - esperado) / abs(esperado)

    print("Checagens do modelo cinetico")
    print("-" * 62)

    # 1. forma integrada de 2a ordem (H+ isolado)
    conc = {"H+": 0.005, "BrO3-": 0.3, "Br-": 0.3}
    linhas, meta = gerar_dados(conc, "H+", 1.0, 60.0, 0.0, semente=1)
    tempos = [l[0] for l in linhas]
    concs = [l[1] for l in linhas]
    a, _, r2 = regressao_linear(tempos, [1.0 / c for c in concs])
    esperado = 6.0 * K_REF * 0.3 * 0.3
    checar("H+ isolado: 1/[H+] cresce com inclinacao 6.k.[BrO3-].[Br-]",
           relativo(a, esperado) < 1e-6 and r2 > 0.9999,
           "obtido %.6f, esperado %.6f" % (a, esperado))

    # 2. primeira ordem no bromato
    conc = {"H+": 0.2, "BrO3-": 0.002, "Br-": 0.3}
    linhas, meta = gerar_dados(conc, "BrO3-", 1.0, 60.0, 0.0, semente=1)
    tempos = [l[0] for l in linhas]
    concs = [l[1] for l in linhas]
    a, _, r2 = regressao_linear(tempos, [math.log(c) for c in concs])
    esperado = -K_REF * 0.2 ** 2 * 0.3
    checar("BrO3- isolado: ln[BrO3-] decai com inclinacao -k.[H+]^2.[Br-]",
           relativo(a, esperado) < 1e-6 and r2 > 0.9999,
           "obtido %.6f, esperado %.6f" % (a, esperado))

    # 3. primeira ordem no brometo, com fator estequiometrico 5
    conc = {"H+": 0.1, "BrO3-": 0.3, "Br-": 0.002}
    linhas, meta = gerar_dados(conc, "Br-", 1.0, 60.0, 0.0, semente=1)
    tempos = [l[0] for l in linhas]
    concs = [l[1] for l in linhas]
    a, _, r2 = regressao_linear(tempos, [math.log(c) for c in concs])
    esperado = -5.0 * K_REF * 0.3 * 0.1 ** 2
    checar("Br- isolado: ln[Br-] decai com inclinacao -5.k.[BrO3-].[H+]^2",
           relativo(a, esperado) < 1e-6 and r2 > 0.9999,
           "obtido %.6f, esperado %.6f" % (a, esperado))

    # 4. metodo integral identifica a ordem certa em cada caso
    casos = [("H+", {"H+": 0.005, "BrO3-": 0.3, "Br-": 0.3}, 2),
             ("BrO3-", {"H+": 0.2, "BrO3-": 0.002, "Br-": 0.3}, 1),
             ("Br-", {"H+": 0.1, "BrO3-": 0.3, "Br-": 0.002}, 1)]
    ok_ordens = True
    for especie, c, ordem_esperada in casos:
        linhas, _ = gerar_dados(c, especie, 2.0, 60.0, 1.0, semente=7)
        _, melhor = metodo_integral([l[0] for l in linhas], [l[1] for l in linhas])
        if melhor["ordem"] != ordem_esperada:
            ok_ordens = False
            print("      %s: ordem %d obtida, esperada %d"
                  % (especie, melhor["ordem"], ordem_esperada))
    checar("metodo integral identifica ordem 2 (H+) e ordem 1 (BrO3-, Br-)",
           ok_ordens)

    # 5. serie completa -> ordens e constante de velocidade
    roteiro = [
        ("H+", {"H+": 0.005, "BrO3-": 0.3, "Br-": 0.3}),
        ("H+", {"H+": 0.0025, "BrO3-": 0.3, "Br-": 0.3}),
        ("H+", {"H+": 0.001, "BrO3-": 0.3, "Br-": 0.3}),
        ("BrO3-", {"H+": 0.2, "BrO3-": 0.002, "Br-": 0.3}),
        ("BrO3-", {"H+": 0.2, "BrO3-": 0.001, "Br-": 0.3}),
        ("BrO3-", {"H+": 0.2, "BrO3-": 0.0005, "Br-": 0.3}),
        ("Br-", {"H+": 0.1, "BrO3-": 0.3, "Br-": 0.002}),
        ("Br-", {"H+": 0.1, "BrO3-": 0.3, "Br-": 0.001}),
        ("Br-", {"H+": 0.1, "BrO3-": 0.3, "Br-": 0.0005}),
    ]
    def serie(erro_pct):
        lista = []
        for i, (isolado, c) in enumerate(roteiro, start=1):
            linhas, _ = gerar_dados(c, isolado, 1.0, 90.0, erro_pct,
                                    semente=100 + i)
            t = [l[0] for l in linhas]
            cc = [l[1] for l in linhas]
            lista.append({"nome": "Exp. %d" % i, "isolado": isolado,
                          "c0": c[isolado], "v0": velocidade_inicial(t, cc),
                          "concentracoes": dict(c)})
        return lista

    def maiores_erros_ordem(experimentos):
        """Maior desvio de ordem e um resumo 'H+=2.00 BrO3-=1.00 Br-=1.00'."""
        resultados = analisar_serie(experimentos)
        pior = 0.0
        resumo = []
        for especie, esperada in (("H+", 2), ("BrO3-", 1), ("Br-", 1)):
            info = resultados[especie]
            if "erro" in info:
                resumo.append("%s: %s" % (especie, info["erro"]))
                pior = float("inf")
            else:
                pior = max(pior, abs(info["ordem"] - esperada))
                resumo.append("%s=%.2f" % (especie, info["ordem"]))
        return pior, "  ".join(resumo)

    # 5a. sem ruído o método tem de acertar a ordem
    exatos = serie(0.0)
    pior, resumo = maiores_erros_ordem(exatos)
    checar("metodo das velocidades iniciais devolve n = 2, 1, 1 sem ruido",
           pior < 0.05, resumo)

    # 5b. com 1 % de ruído a ordem oscila, porque são só 3 experimentos por
    # reagente; a tolerância vem do que foi medido em 300 sementes (pior 0,32)
    ruidosos = serie(1.0)
    pior, resumo = maiores_erros_ordem(ruidosos)
    checar("ordens com 1 %% de ruido ficam a menos de 0,4 do verdadeiro",
           pior < 0.4, resumo)

    # 5c. k com a série ruidosa — o critério da demonstração
    ordens = {esp: ESPECIES[esp]["ordem"] for esp in ESPECIES}
    k = calcular_k(ruidosos, ordens)
    checar("k recuperado dentro de 12 %% de %.4g (obtido %.4g)"
           % (K_REF, k["media"]), relativo(k["media"], K_REF) < 0.12)

    # 5d. sem ruído k tem de voltar quase exatamente ao valor de referência;
    # esta é a checagem que denuncia erro de fator estequiométrico
    k_exato = calcular_k(exatos, ordens)
    checar("k sem ruido volta a %.4g (obtido %.4g)"
           % (K_REF, k_exato["media"]),
           relativo(k_exato["media"], K_REF) < 0.02)

    # 6. leitura de numeros com virgula
    ok_num = (abs(numero("0,005") - 0.005) < 1e-12
              and abs(numero("1.234,5") - 1234.5) < 1e-9
              and abs(numero("0.25") - 0.25) < 1e-12)
    checar("leitura de numeros aceita virgula e ponto", ok_num)

    # 7. o criterio de isolamento avisa quando o reagente nao esta em excesso
    avisos = validar_isolamento({"H+": 0.2, "BrO3-": 0.1, "Br-": 0.1}, "H+")
    checar("criterio de isolamento avisa quando as concentracoes sao parecidas",
           len(avisos) >= 2)

    # 8. a interface constroi as cinco abas (pulado se nao houver tela)
    if not TK_DISPONIVEL:
        print("  [pulado] interface: Tkinter nao disponivel neste Python")
    else:
        app = None
        try:
            app = Aplicativo()
            app.update_idletasks()
            total_abas = len(app.nb.tabs())
            checar("interface constroi as 5 abas sem erro", total_abas == 5,
                   "construiu %d abas" % total_abas)
        except tk.TclError as erro:
            print("  [pulado] interface: nao ha tela disponivel (%s)" % erro)
        except Exception as erro:                          # noqa: BLE001
            checar("interface constroi as 5 abas sem erro", False, repr(erro))
        finally:
            if app is not None:
                try:
                    app.destroy()
                except Exception:                          # noqa: BLE001
                    pass

    print("-" * 62)
    if falhas[0] == 0:
        print("Todas as checagens passaram.")
    else:
        print("%d checagem(ns) falharam." % falhas[0])
    return 0 if falhas[0] == 0 else 1


def iniciar_interface():
    if not TK_DISPONIVEL:
        print("Tkinter nao esta disponivel neste Python.")
        print("Windows: reinstale o Python marcando 'tcl/tk and IDLE'.")
        print("Linux:   sudo apt install python3-tk")
        print("Enquanto isso, as checagens do modelo rodam com: "
              "python simulacao_cinetica.py --teste")
        return 1
    try:
        app = Aplicativo()
    except tk.TclError as erro:
        print("Nao foi possivel abrir a janela: %s" % erro)
        print("Se este terminal nao tem tela (servidor), rode --teste.")
        return 1
    except Exception as erro:                             # noqa: BLE001
        traceback.print_exc()
        print()
        print("A interface falhou ao iniciar: %s" % erro)
        print("Copie a mensagem acima para quem estiver te ajudando com o codigo.")
        return 1
    app.mainloop()
    return 0


def main():
    argumentos = sys.argv[1:]
    if any(a in ("--teste", "--test", "-t") for a in argumentos):
        return executar_testes()
    return iniciar_interface()


if __name__ == "__main__":
    sys.exit(main())
