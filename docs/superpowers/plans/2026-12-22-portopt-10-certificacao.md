# PortOpt — Plano 10: certificação exata dos resultados

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Um verificador em Python que confere cada resultado do solver em racionais exatos, uma bateria de casos aleatórios e degenerados sobre ele, e a suíte C++ do núcleo sob ASan e UBSan no CI.

**Architecture:** O verificador fica em `python/tests/certificate/` e reconstrói o problema em `Fraction` a partir dos `double` do usuário. Violação, distância ao ótimo e factibilidade são três módulos independentes, e `certify` os junta numa lista de falhas. A distância vem de um limite inferior dual, válido para quaisquer multiplicadores. Nada em `src/` muda.

**Tech Stack:** Python 3.11–3.14 (`fractions`, `math.isqrt`, `random`, pytest, mypy estrito, uv), GoogleTest, GCC 15, GitHub Actions.

**Spec:** `docs/superpowers/specs/2026-12-22-portopt-certificate-design.md` ("spec").

## Global Constraints

- `STYLEGUIDE.md`: sem `else`, `elif` nem ternário composto; no máximo 60 linhas, 5 parâmetros e 3 níveis de aninhamento por função; no máximo 8 módulos por pasta. Conferir com `python tests/style/check_style.py`.
- Commits **sem** trailer `Co-Authored-By` (CONTRIBUTING.md). `docs/superpowers/` em português; código e demais documentos em inglês.
- O verificador usa só a biblioteca padrão. `portopt` e `numpy` aparecem apenas para montar a entrada e obter o resultado. Nenhuma métrica de `po.Data` entra numa conta do verificador.
- Nenhuma mudança em `src/`, `include/` ou nos bindings. Um defeito achado é relatado ao autor, não corrigido aqui.
- Proibido: afrouxar um limite, retirar um caso, `ctest -E`, `GTEST_SKIP`, supressão de sanitizer ou `ASAN_OPTIONS` para esconder um erro. A única marca permitida é o `xfail(strict=True)` da Task 5.
- Geradores portáveis: `random.Random(seed).uniform/randint/choice` e só `+ - * /`. Sem `numpy.random`, sem LAPACK, sem `**` fracionário: os mesmos casos em toda plataforma.
- O conjunto dos testes de `certificate/` termina em até 60 s.
- Rodar: `PORTOPT_LIB=<lib construída> uv run --project python --python 3.14 pytest python/tests/certificate -q`, e o `mypy` do CI: `uv run --project python --python 3.14 mypy --config-file python/pyproject.toml python/src python/tests python/benchmarks`.

## O que um rascunho descartável já mostrou

O rascunho rodou contra a biblioteca atual, antes deste plano. Os números abaixo orientam os limites, e a Task 6 os mede de novo.

- **Resultados aleatórios** (oito objetivos, `n` de 2 a 8, cerca de 14 mil resultados): violação máxima de `1e-14`; distância ao ótimo de até cerca de `4 eps cond(Sigma)`. O resíduo KKT de `RISK_PARITY` fica em até `2.4 eps cond(Sigma)`. Daí o limite `64 eps cond(Sigma)`.
- **Vértices com o retorno-alvo no máximo** (400 casos): 400 `OPTIMAL`. Com a correção de `32a68f7` desfeita, 28 viram `INFEASIBLE`, e a regra das três zonas acusa todos.
- **Um defeito conhecido.** Nesses vértices, quando duas médias diferem por menos de cerca de `1e-5` relativo, 20 de 400 resultados `OPTIMAL` violam um limite acima da tolerância documentada (`1e-12`), por até `8e-8`. Reprodução mínima: `mu = [0.0700000001, 0.07, 0.14]`, `cov = diag(0.04, 0.09, 0.16)`, `bounds = (0, 0.45)`, `target_return = 0.10150000004500002` dá o peso `0.450000215`. Com a correção de `32a68f7` desfeita a violação máxima é `2e-14`: nesses casos, a correção troca um falso `INFEASIBLE` por um limite violado.
- **Sanitizers** (`-O1`, GCC 13, GoogleTest 1.14, 4 núcleos): 95 s de compilação e 106 s de testes. Os 446 testes passam e `src/` não tem nenhum erro. Os únicos erros são dos próprios testes (Task 7); para chegar a eles, só o rascunho desligou `alloc_dealloc_mismatch`.

## Ajustes em relação à spec

1. O teto de volatilidade é comparado na escala `|w|'|Sigma||w|`, a do arredondamento da própria conta. As outras linhas usam `max(1, |rhs|, |w|max)`.
2. A distância ao ótimo é aprovada quando `gap <= 64 eps cond(Sigma) scale + 1e-12 size`. `scale` é o maior termo de `f` no ponto, e `size` o maior termo que `f` pode ter com pesos daquele tamanho. O segundo termo cobre o ótimo todo em caixa, em que `f` é zero, e corresponde ao que uma violação permitida de `1e-12` pode mudar em `f`.
3. A violação do defeito acima fica num teste próprio, `xfail(strict=True)`: o CI fica verde, e o teste falha no dia em que o defeito for corrigido, para que a marca saia. Todos os outros limites continuam valendo para esses casos.

## Review Focus

1. **Resultado sem ponto** (`NaN` com status `OPTIMAL`, ou `NOT_CONVERGED`): `certify` devolve uma falha legível, nunca uma exceção de `Fraction`. (Task 4: `test_nan_weights_are_a_failure`.)
2. **Um único ativo:** todos os objetivos certificam com `n = 1`. (Task 5: `test_single_asset`.)
3. **Limites por peso com infinitos misturados**, em que parte dos pesos tem só um lado. É onde o limite dual depende da curvatura. (Task 5: `test_mixed_infinite_bounds`.)
4. **Ótimo todo em caixa**, com `f` igual a zero e pesos de `1e-13`: não pode dar uma distância relativa enorme. (Task 5: `test_all_cash_optimum`.)
5. **Teto de volatilidade a poucos `eps` da volatilidade mínima**, dos dois lados. (Task 5: `test_cap_around_the_minimum_volatility`.)

---

### Task 1: Aritmética exata e o problema em racionais

**Files:**
- Create: `python/tests/certificate/rationals.py`, `python/tests/certificate/exact_problem.py`
- Create: `python/tests/certificate/test_rationals.py`
- Modify: `python/tests/conftest.py`

**Interfaces:**
- Produces, em `rationals.py`:
  - `Vector = list[Fraction]`, `Matrix = list[Vector]`, `EPSILON = Fraction(1, 2**52)`
  - `exact(values: Iterable[float]) -> Vector`: converte sem arredondar; `ValueError` em valor não finito
  - `dot(a: Vector, b: Vector) -> Fraction`, `times(matrix: Matrix, x: Vector) -> Vector`
  - `solve(matrix: Matrix, rhs: Vector) -> Vector`: eliminação de Gauss sem pivoteamento, para matriz positiva definida
  - `sqrt_below(x: Fraction) -> Fraction`, `sqrt_above(x: Fraction) -> Fraction`: por `math.isqrt`, com distância relativa de até `2**-200`
- Produces, em `exact_problem.py`:
  - `@dataclass(frozen=True) class Market` com `mu`, `cov`, `risk_free`, `returns`, `benchmark` (tipos `list[float]`, `list[list[float]]`, `float` ou `None`; só `cov` é obrigatório)
  - `@dataclass(frozen=True) class Problem` com `objective: po.Objective`, `market: Market`, `settings: dict[str, Any]` (os argumentos nomeados de `po.Spec`) e `solve(self) -> po.Result`
  - `@dataclass(frozen=True) class Rows` com `lower: list[Fraction | None]`, `upper: list[Fraction | None]`, `target: tuple[Vector, Fraction] | None`, `leverage: Fraction | None`, `risky: int`. O orçamento `1'x = 1` está sempre presente, sobre todas as entradas.
  - `rows_of(problem: Problem) -> Rows`: com caixa, ela é a última entrada, e o vetor do retorno-alvo é `(mu, rf)`. Em `MAX_SHARPE` e `MAX_DIVERSIFICATION` só entram os ativos de risco.
  - `covariance_of(problem) -> Matrix`, `excess_of(problem) -> Vector` (`mu - rf`, com `rf = 0` sem caixa)
  - `quadratic_of(problem) -> tuple[Matrix, Vector]`: `(G, g)` de `0.5 w'Gw + g'w` para os cinco objetivos quadráticos, segundo a tabela `(a, b)` de `docs/guide/math.md` e, em `TRACKING_ERROR`, `G = 2 R~'R~`, `g = -2 R~'(b - rf 1)`. Os padrões são `risk_aversion = 5` e `importance = 0.5`.

- [ ] **Step 1: Testes que falham**, em `test_rationals.py`:

```python
def test_exact_keeps_every_bit() -> None:
    assert exact([0.1]) == [Fraction(3602879701896397, 36028797018963968)]
    with pytest.raises(ValueError, match="not finite"):
        exact([float("nan")])


def test_solve_is_exact() -> None:
    matrix = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(3)]]
    assert solve(matrix, [Fraction(1), Fraction(0)]) == [Fraction(3, 5), Fraction(-1, 5)]


@pytest.mark.parametrize("x", [Fraction(0), Fraction(2), Fraction(1, 10**40), Fraction(10**40, 3)])
def test_square_roots_enclose(x: Fraction) -> None:
    low, high = sqrt_below(x), sqrt_above(x)
    assert low**2 <= x <= high**2
    assert high - low <= high / 2**199


def test_quadratic_of_utility_with_cash() -> None:
    market = Market(mu=[0.5], cov=[[0.25]], risk_free=0.125)
    problem = Problem(po.Objective.UTILITY, market, {"risk_aversion": 2.0})
    assert quadratic_of(problem) == ([[Fraction(1, 2)]], [Fraction(-3, 8)])


def test_rows_of_the_ratio_objectives_leave_the_cash_out() -> None:
    market = Market(mu=[0.5, 0.25], cov=[[1.0, 0.0], [0.0, 1.0]], risk_free=0.125)
    rows = rows_of(Problem(po.Objective.MAX_SHARPE, market, {"bounds": (0.0, math.inf)}))
    assert (rows.lower, rows.upper, rows.risky) == ([0, 0], [None, None], 2)
```

- [ ] **Step 2: Rodar e ver falhar.** Esperado: `ModuleNotFoundError: No module named 'rationals'`.
- [ ] **Step 3: Implementar.** Em `conftest.py`, `collect_ignore_glob` passa a `["test_*.py", "certificate/test_*.py"]`, para a pasta ser ignorada sem a biblioteca nativa. Não criar `__init__.py` nem um segundo `conftest.py`, porque o mypy recusa dois módulos de mesmo nome.
- [ ] **Step 4: Rodar e ver passar:** `test_rationals.py`, `python/tests` inteiro, mypy e `check_style.py`.
- [ ] **Step 5: Commit.** `test(certificate): exact arithmetic and the problem in rationals`

---

### Task 2: Violação e menor violação possível

**Files:**
- Create: `python/tests/certificate/feasibility.py`
- Modify: `python/tests/certificate/test_rationals.py`

**Interfaces:**
- Consumes: Task 1.
- Produces:
  - `TOLERANCE = Fraction(1, 10**12)`
  - `violation(problem: Problem, weights: Vector) -> Fraction`: a maior violação, com as escalas do ajuste 1. `max_volatility` conta como `(w'Sw - s^2) / (2 max(s^2, |w|'|S||w|))`, e `target_volatility` como o módulo da mesma expressão. Nos objetivos de razão com caixa, o peso da caixa tem de ser exatamente 0.
  - `smallest_violation(rows: Rows, extra: tuple[Vector, Fraction] | None = None) -> Fraction`: o menor `t >= 0` tal que toda linha vale com folga `t max(1, |rhs|)`. `extra = (a, b)` acrescenta a linha `a'x <= b`.

- [ ] **Step 1: Testes que falham.** Valores exatos, à mão:

```python
def rows(n: int, upper: Fraction | None, leverage: Fraction | None = None) -> Rows:
    return Rows(lower=[Fraction(0)] * n, upper=[upper] * n, target=None, leverage=leverage, risky=n)


def test_smallest_violation_by_hand() -> None:
    assert smallest_violation(rows(3, Fraction(1, 2))) == 0
    # sum x >= 1 - t with x <= 1/4 + t gives 3/4 + 3t >= 1 - t.
    assert smallest_violation(rows(3, Fraction(1, 4))) == Fraction(1, 16)
    # sum |x| <= 1/2 + t against sum x >= 1 - t.
    assert smallest_violation(rows(2, None, Fraction(1, 2))) == Fraction(1, 4)
    # x_0 <= -1 + t against x_0 >= -t.
    extra = ([Fraction(1), Fraction(0)], Fraction(-1))
    assert smallest_violation(rows(2, None), extra) == Fraction(1, 2)


def test_violation_is_exact() -> None:
    market = Market(mu=None, cov=[[1.0, 0.0], [0.0, 1.0]])
    problem = Problem(po.Objective.MIN_VARIANCE, market, {"bounds": (0.0, 0.5)})
    assert violation(problem, exact([0.5, 0.5])) == 0
    assert violation(problem, exact([0.75, 0.25])) == Fraction(1, 4)
```

- [ ] **Step 2: Rodar e ver falhar.**
- [ ] **Step 3: Implementar.** Um simplex de uma fase. As variáveis são `x = p - q` e `t`, todas `>= 0`, e cada igualdade vira duas desigualdades. A alavancagem usa `sum(p + q)` sobre os ativos de risco. O primeiro pivô põe `t` na base pela linha de menor `b_k / escala_k`, o que torna o dicionário factível. Depois minimiza `t` pela regra de Bland (menor índice entra; empate na razão, menor índice sai), que não entra em ciclo.
- [ ] **Step 4: Rodar e ver passar,** com mypy e estilo.
- [ ] **Step 5: Commit.** `test(certificate): exact violation and the smallest attainable one`

---

### Task 3: Distância ao ótimo e resíduo KKT

**Files:**
- Create: `python/tests/certificate/gap.py`, `python/tests/certificate/test_certify.py`

**Interfaces:**
- Consumes: Tasks 1 e 2.
- Produces:
  - `@dataclass(frozen=True) class Gap` com `value`, `scale`, `size` (`Fraction`) e `within(self, relative: Fraction) -> bool`, que é `value <= relative * scale + TOLERANCE * size`
  - `optimality_gap(problem: Problem, result: po.Result) -> Gap`, para todos os objetivos menos `RISK_PARITY`
  - `kkt_residual(problem: Problem, result: po.Result) -> Gap`, para `RISK_PARITY`
  - `minimum_variance(problem: Problem) -> tuple[Fraction, Fraction] | None`: `(w'Sigma w - gap, w'Sigma w)` da solução `MIN_VARIANCE` com os mesmos `bounds`, `leverage` e `target_return`; `None` se ela não for `OPTIMAL`

**A matemática** (`w` são os pesos devolvidos; `x`, qualquer ponto factível):

1. *Limite linear.* Dados `c` e multiplicadores `lam` (orçamento), `eta` (retorno `m'x = r`) e `nu >= 0` (alavancagem), seja `d = c - lam 1 - eta m` e `d = e + rho`. Então `c'x >= V + rho'x`, com `V = lam + eta r - nu L + sum_i min (e_i x_i + nu |x_i|)`, o mínimo sobre `[l_i, u_i]` nos ativos de risco (sem `nu` na caixa), avaliado nos extremos finitos e em 0, se estiver dentro. Onde `u_i` é infinito exige-se `e_i >= -nu`; onde `l_i` é infinito, `e_i <= nu`.
2. *Duas divisões de `d`,* ambas válidas; fica a que dá a menor distância.
   - (a) `e = d` projetado nessas condições.
   - (b) Onde o multiplicador do limite é 0, `e_i = -nu sign(w_i)`, ou `d_i` cortado em `[-nu, nu]` se `w_i = 0`; nos outros, como em (a). A caixa usa sempre (a), e ali `rho` tem de ser 0.
3. *Quadráticos.* `c = Gw + g` e `gap = c'w - V - rho'w + 0.5 rho'G^-1 rho`.
4. *`MAX_RETURN`.* `k = -lambda_vol / (2 s) >= 0`, `c = -mu~ + 2 k Sigma w` e `gap = -mu~'w - V + k (w'Sigma w + s^2) + s sqrt(rho'Sigma^-1 rho)`.
5. *Razões.* `v = mu~` ou `sqrt(diag Sigma)` (por `sqrt_below`; o erro relativo de `2**-200` é desprezado e dito no docstring), `c = (v'w / w'Sigma w) Sigma w - v`, com `lam` e `nu` do resultado multiplicados por `sqrt(w'Sigma w)`. A distância na razão é `max(0, -V) sqrt(1'Sigma^-1 1) + sqrt(rho'Sigma^-1 rho)`. Vale por Cauchy-Schwarz.
6. *Multiplicadores.* `nu = max(0, -lambda_lev)`; um multiplicador `NaN` de restrição ausente vale 0. Com caixa, `lam = -eta rf - beta_0` nos itens 3 e 4 e `lam = -beta_0` no 5. Raízes sempre arredondadas para o lado que aumenta a distância.
7. *Escalas.* `scale`: `max(0.5 w'Gw, |g'w|)`; em `MAX_RETURN`, `max(max_i |mu~_i w_i|, k s^2)`; nas razões, `|v'w| / vol`. `size`: `X^2 max_i G_ii + X max_i |g_i|`, `X max_i |mu~_i|` e a própria `scale`, com `X = max_i |w_i|`, caixa incluída.
8. *`RISK_PARITY`.* O maior componente em módulo de `grad f - lam 1 - eta mu - lambda_vol Sigma w / vol - beta`, com `grad f` de `docs/guide/math.md`. `scale = size = 2 max_i (|Sigma||w|)_i / w'Sigma w`. Um `beta_i` não nulo exige o peso no limite daquele sinal dentro de `TOLERANCE`; senão, `ValueError`.

- [ ] **Step 1: Testes que falham.** O resultado é adulterado por `dataclasses.replace`:

```python
IDENTITY = Market(mu=None, cov=[[1.0, 0.0], [0.0, 1.0]])


@pytest.mark.parametrize("step", [0.0, 2.0**-10])
def test_gap_is_the_excess_variance(step: float) -> None:
    problem = Problem(po.Objective.MIN_VARIANCE, IDENTITY, {})
    # The exact multiplier 2 / A is 1, and w'w at (1/2 + h, 1/2 - h) is 1/2 + 2 h^2.
    weights = np.array([0.5 + step, 0.5 - step])
    result = replace(problem.solve(), weights=weights, budget_multiplier=1.0)
    assert optimality_gap(problem, result).value == 2 * Fraction(step) ** 2


def test_gap_stays_a_bound_with_wrong_multipliers() -> None:
    problem = Problem(po.Objective.MIN_VARIANCE, IDENTITY, {"bounds": (0.0, 1.0)})
    wrong = replace(problem.solve(), budget_multiplier=0.9)
    assert optimality_gap(problem, wrong).value > 0


def test_minimum_variance_encloses() -> None:
    bounds = minimum_variance(Problem(po.Objective.MAX_RETURN, IDENTITY, {}))
    assert bounds is not None
    assert all(abs(bound - Fraction(1, 2)) <= 4 * EPSILON for bound in bounds)
```

  E `test_gap_is_small_for_each_objective`, parametrizado nos oito objetivos, com `mu = [0.05, 0.08, 0.11]`, a covariância 3×3 de `python/tests/test_min_variance.py`, `bounds = (0.0, 0.6)`, `max_volatility = 0.25` em `MAX_RETURN`, e em `TRACKING_ERROR` um painel literal 5×3 com benchmark. Exige `optimality_gap(...).within(64 * EPSILON * 10)`. `test_kkt_residual_of_risk_parity` faz o mesmo com `risk_budget = [0.5, 0.3, 0.2]` e `target_volatility = 0.17`, mais uma cópia com o peso deslocado em `1e-3`, que tem de ficar fora do limite.
- [ ] **Step 2: Rodar e ver falhar.**
- [ ] **Step 3: Implementar.** Função por item acima; o limite linear do item 1 é uma só, usada por 3, 4 e 5.
- [ ] **Step 4: Rodar e ver passar,** com mypy e estilo.
- [ ] **Step 5: Commit.** `test(certificate): a proven bound on the distance to the optimum`

---

### Task 4: `certify`, e o verificador contra resultados adulterados

**Files:**
- Create: `python/tests/certificate/certify.py`
- Modify: `python/tests/certificate/test_certify.py`

**Interfaces:**
- Consumes: Tasks 1 a 3.
- Produces:
  - `certify(problem: Problem, result: po.Result, relative: Fraction) -> list[str]`: as falhas, em inglês; vazia quando o resultado está certificado. Cada mensagem começa por `violation`, `gap`, `kkt` ou `status`.
  - `class Feasibility(enum.Enum)`: `FEASIBLE`, `BORDERLINE`, `INFEASIBLE`
  - `feasibility_of(problem: Problem) -> Feasibility`

**As regras:**

| Status | Falha quando |
|---|---|
| `OPTIMAL` | `violation > TOLERANCE`; o gap ou o resíduo KKT não está `within(relative)`; há peso não finito |
| `OPTIMAL` com `lambda_vol = -inf` | o limite inferior da variância mínima é menor que `s^2 (1 - 4e-12)`. Não calcula gap |
| `INFEASIBLE` | `feasibility_of` é `FEASIBLE` |
| `UNBOUNDED` | o objetivo não é uma razão, há alavancagem, ou não existe par `i != j` com `upper_i` e `lower_j` infinitos |
| `NOT_CONVERGED` | sempre, menos em `RISK_PARITY` |

`feasibility_of` junta as partes pela pior delas:

- *Linhas:* `v = smallest_violation(rows)`. `v <= 4 EPSILON` é `FEASIBLE`; `v > TOLERANCE` é `INFEASIBLE`; entre os dois, `BORDERLINE`.
- *Razões:* com a linha `-v'x <= 0`, violação acima de `TOLERANCE` é `INFEASIBLE`. Com `-v'x <= -1e-9 |v|max`, violação de até `4 EPSILON` é `FEASIBLE`. O resto é `BORDERLINE`. Com caixa, limites da caixa que excluem 0 são `INFEASIBLE`.
- *Volatilidade* (`max_volatility` ou `target_volatility`): com `(low, high) = minimum_variance(problem)`, `low > s^2 (1 + 4e-12)` é `INFEASIBLE`; `high <= s^2 (1 + 8 EPSILON)` é `FEASIBLE`; entre os dois, ou com `None`, `BORDERLINE`.

- [ ] **Step 1: Testes que falham.** O ótimo de `BOXED` tem o ativo 0 no limite 0.6, então o deslocamento de `1e-3` tem de sair do limite: para o outro lado a variância cai, e o erro aparece como `violation`. `BOXED` é o `MIN_VARIANCE` 3×3 da Task 3 com `bounds = (0.0, 0.6)`, e `LIMIT = 640 * EPSILON`:

```python
def test_a_true_result_is_certified() -> None:
    assert certify(BOXED, BOXED.solve(), LIMIT) == []


@pytest.mark.parametrize(
    ("kind", "change"),
    [
        ("violation", lambda r: replace(r, weights=r.weights + np.array([1e-9, 0.0, 0.0]))),
        ("gap", lambda r: replace(r, weights=r.weights + np.array([-1e-3, 1e-3, 0.0]))),
        ("gap", lambda r: replace(r, budget_multiplier=-r.budget_multiplier)),
        ("status", lambda r: replace(r, status=po.SolveStatus.INFEASIBLE)),
        ("status", lambda r: replace(r, status=po.SolveStatus.UNBOUNDED)),
        ("status", lambda r: replace(r, status=po.SolveStatus.NOT_CONVERGED)),
    ],
)
def test_a_tampered_result_is_refused(kind: str, change: Callable[[po.Result], po.Result]) -> None:
    failures = certify(BOXED, change(BOXED.solve()), LIMIT)
    assert [failure for failure in failures if failure.startswith(kind)]


def test_nan_weights_are_a_failure() -> None:
    result = replace(BOXED.solve(), weights=np.full(3, np.nan))
    assert certify(BOXED, result, LIMIT) == ["violation: the weights are not finite"]
```

  `test_feasibility_zones` usa dois ativos com `bounds = (0.0, u)`: `u = 0.5` dá `FEASIBLE`, `u = 0.5 - 1e-14` dá `BORDERLINE` e `u = 0.4` dá `INFEASIBLE`. `test_infeasible_is_accepted_only_when_true` resolve o caso `u = 0.4` e espera `[]`, e um `MAX_SHARPE` só comprado com todas as médias abaixo de `rf` e espera `[]`.
- [ ] **Step 2: Rodar e ver falhar.**
- [ ] **Step 3: Implementar** com uma tabela de status para função, sem `elif`.
- [ ] **Step 4: Rodar e ver passar,** com mypy e estilo.
- [ ] **Step 5: Commit.** `test(certificate): certify a result, and refuse a tampered one`

---

### Task 5: A bateria

**Files:**
- Create: `python/tests/certificate/test_battery.py`

**Interfaces:**
- Consumes: `Market`, `Problem`, `certify`, `EPSILON`.
- Produces: `covariance(random: Random, n: int, cond: float) -> list[list[float]]`. O espectro é `0.04 / (1 + (cond - 1) i / (n - 1))`, girado por `n` reflexões de Householder de vetores uniformes em `[-1, 1]`, em laços de Python (sem produto do `numpy`), e simetrizado por `0.5 (a + b)`.

O limite de cada caso é `64 * EPSILON * cond`, com o `cond` pedido ao gerador. Em `TRACKING_ERROR` usa-se o mesmo limite do sorteio. Uma falha mostra objetivo, semente, `settings` e a lista de `certify`.

- [ ] **Step 1: Escrever os testes.**
  - `test_random_problems`, parametrizado por `cond` em `(1e2, 1e5, 1e8)`: 200 sorteios, cada um com os nove objetivos. `n` de 2 a 8, `mu` em `[-0.05, 0.15]`, caixa (`rf = 0.02`) em metade, `leverage` em `[0.9, 2.5]` em 40%, `target_return` em metade dos casos que o aceitam, e limites entre nenhum, `(0, 1)`, `(-0.3, 0.6)`, `(0, inf)` e `(-inf, 0.7)`. `max_volatility` é de 0,3 a 1,5 vez `sqrt(cov[0][0])`. `RISK_PARITY` vai sem caixa nem alavancagem. Asserta também que a bateria exercitou os ramos: ao menos 100 `OPTIMAL` em cada objetivo, ao menos 20 com `leverage_multiplier < 0` e ao menos 10 `INFEASIBLE`.
  - `test_vertex_targets`: 400 problemas `MIN_VARIANCE` com `bounds = (0, u)`, `u` em `(0.35, 0.4, 0.6, 1.0)`, e o alvo obtido enchendo os ativos em ordem de `mu`, em `double`. Na metade ímpar, um par de médias difere pelo fator `1 + g`, com `g` em `(1e-5, 1e-6, 1e-7, 1e-8, 1e-9)`. Exige `OPTIMAL` em todos e, em `certify`, nenhuma falha. A exceção é `violation` na metade ímpar, que cabe ao teste seguinte.
  - `test_vertex_targets_with_nearly_equal_means_hold_their_bounds`: nenhuma falha `violation` na metade ímpar, com a marca `@pytest.mark.xfail(strict=True, reason="an OPTIMAL vertex breaks a bound by up to 1e-7; see docs/guide/validation.md")`.
  - `test_largest_attainable_target`: o caso de 8 ativos de `MinVariance.TargetReturnAtTheLargestAttainable` (`tests/unit/problems/min_variance_test.cpp`), com os literais copiados. Status `OPTIMAL`, e `certify(problem, replace(result, status=INFEASIBLE), limit)` tem uma falha `status`.
  - `test_single_asset`, `test_mixed_infinite_bounds` (limites inferiores alternando `-inf`, `0`, `-0.2` e superiores `0.7`, `inf`), `test_all_cash_optimum` (médias `-0.05`, `rf = 0.02`, limites `(0, 1)`), `test_fixed_weight` (limites `0.1` e `0.1` no primeiro ativo), `test_leverage_of_one_without_cash` e `test_equal_means` (com e sem alvo igual à média). Cada um com 30 sorteios, 10 por `cond`, em todos os objetivos que aceitam a configuração.
  - `test_cap_around_the_minimum_volatility`: `MAX_RETURN` com o teto em `float(sqrt_above(minimum_variance(problem)[1]))` vezes `1 - 1e-6`, `1 - 1e-11`, `1 - 1e-13`, `1`, `1 + 1e-13` e `1 + 1e-9`. Os status esperados são `INFEASIBLE`, `INFEASIBLE` e depois `OPTIMAL`, todos sem falha.
- [ ] **Step 2: Rodar.** Esperado: tudo passa, com um `xfailed`, em até 60 s. Se um caso falhar, **não** mudar o limite nem o caso: reduzir a uma reprodução mínima e relatar ao autor antes de seguir.
- [ ] **Step 3: Conferir contra a versão com o defeito.** Numa cópia fora do repositório, desfazer a parte de `src/` de `32a68f7` (`git show 32a68f7 -- src | patch -R -p1`; um dos trechos precisa ser removido à mão, a condição de `passed_over` em `most_violated_explicit`), construir e rodar `test_battery.py` com `PORTOPT_LIB` apontando para ela. Esperado: `test_vertex_targets` e `test_largest_attainable_target` falham por `status`. Anotar a contagem para a Task 6.
- [ ] **Step 4: Rodar** `python/tests` inteiro em 3.14 e 3.11, mypy e estilo.
- [ ] **Step 5: Commit.** `test(certificate): certify random and degenerate problems of every objective`

---

### Task 6: Documentação e medidas

**Files:**
- Modify: `docs/guide/validation.md`, `ARCHITECTURE.md`, `CHANGELOG.md`

- [ ] **Step 1: Medir.** Por objetivo e por `cond`, a maior violação e o maior `value / (EPSILON cond scale)` da bateria, com um script fora do repositório.
- [ ] **Step 2: Escrever.** Em `validation.md`, uma seção "Exact certification": o que cada status prova, as três zonas, os limites com as medidas, a conferência com `32a68f7` desfeito (contagens da Task 5) e o defeito conhecido, com a reprodução mínima. A política do início do documento e a tabela "Where the tests are" ganham uma linha. `ARCHITECTURE.md` ganha uma linha para `python/tests/certificate/`. Em `CHANGELOG.md`, em `Unreleased`, uma seção `Known limitations` com o limite violado em até `1e-7` nos vértices de médias quase iguais.
- [ ] **Step 3: Conferir** que todo número citado saiu da medida do Step 1, e não do rascunho.
- [ ] **Step 4: Commit.** `docs: the exact certification, its limits and a known bound violation`

---

### Task 7: A suíte do núcleo sob ASan e UBSan

**Files:**
- Modify: `tests/unit/qp/goldfarb_idnani_test.cpp`, `tests/unit/problems/max_return_test.cpp`
- Modify: `.github/workflows/ci.yml`

Dois motivos, ambos nos próprios testes, impedem a suíte de rodar hoje:

- `goldfarb_idnani_test.cpp:36-79` substitui `operator new` e `delete`, mas não as formas `nothrow`. O `std::stable_sort` do GoogleTest aloca pela forma do ASan e libera pela do teste: `alloc-dealloc-mismatch`, antes do primeiro teste.
- `same_bits` (`goldfarb_idnani_test.cpp:677`, `max_return_test.cpp:762`) chama `memcmp` com o `data()` nulo de vetores vazios, o que o UBSan recusa.

- [ ] **Step 1: Ver falhar.** Com `F="-fsanitize=address,undefined"`:

```bash
cmake -S . -B build/sanitized -G Ninja -DCMAKE_BUILD_TYPE=Debug \
  "-DCMAKE_CXX_FLAGS=-O1 $F -fno-sanitize-recover=all" \
  "-DCMAKE_SHARED_LINKER_FLAGS=$F" "-DCMAKE_EXE_LINKER_FLAGS=$F"
cmake --build build/sanitized --parallel
ctest --test-dir build/sanitized --parallel 4 --output-on-failure
```

  Esperado: `alloc-dealloc-mismatch`. O `gtest_discover_tests` roda o executável só para listar os testes, então a falha pode aparecer já na compilação. Onde o download do GoogleTest for bloqueado, acrescentar `-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=<cópia local>`.
- [ ] **Step 2: Corrigir os testes.** Acrescentar as formas `operator new(std::size_t, const std::nothrow_t&) noexcept` e a de `new[]`, por `std::malloc`, como em `tests/benchmarks/alloc_counter.cpp:119`, sem tocar na contagem de falhas. As duas `same_bits` passam a `std::ranges::equal` sobre os vetores com a projeção `std::bit_cast<std::uint64_t>`, que compara os mesmos bits e aceita vetores vazios.
- [ ] **Step 3: Rodar e ver passar** o mesmo comando, e a suíte normal (`gcc-release`). Um erro que venha de `src/` é relatado ao autor, sem correção nem supressão, e a Task para ali.
- [ ] **Step 4: O job.** Em `ci.yml`, `sanitizers` (`name: Core tests under ASan and UBSan`, `ubuntu-24.04`), com a instalação do GCC 15 e as repetições do job `linux-gcc`, o Python 3.14 (para o teste `style`), `-DCMAKE_C_COMPILER=gcc-15 -DCMAKE_CXX_COMPILER=g++-15` e os três comandos do Step 1. O passo equivalente de `cpp.yml`, só para o wrapper, fica como está.
- [ ] **Step 5: Commit.** `ci: run the core tests under ASan and UBSan`

---

## Encerramento

- [ ] `ctest --preset gcc-release`, `pytest python/tests` em 3.14 e 3.11, mypy e `check_style.py`, todos verdes, com um único `xfailed`.
- [ ] `git diff --stat` contra a base sem nenhum arquivo de `src/`, `include/`, `python/src/`, `cpp/include/` ou `csharp/`.
- [ ] Push para `claude/friendly-shannon-ygdzsb`. Pull request só se o autor pedir.
