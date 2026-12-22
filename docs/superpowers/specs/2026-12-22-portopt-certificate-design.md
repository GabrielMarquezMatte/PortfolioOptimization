# Certificação exata dos resultados — design

2026-12-22. Pedido do autor: avaliar se a verificação formal é possível e desejável nesta biblioteca. O autor aprovou a
direção (certificar resultados, só nos testes e no CI). As regras abaixo são propostas, à espera da aprovação dele.

## Intenção

Os testes conferem os resultados em `double`, com tolerâncias. Este trabalho acrescenta um verificador independente que
confere cada resultado em aritmética racional exata, contra os `double` que o usuário passou. Ele não prova o código do
solver: prova, caso a caso, quanto o resultado viola as restrições e quão longe pode estar do ótimo. A leitura do
Claude, a corrigir se estiver errada: o objetivo é ter segurança para continuar mexendo no solver.

## Metas

- Um verificador em Python, só com a biblioteca padrão (`fractions`), em `python/tests/certificate/`. Ele usa o pacote
  `portopt` apenas para obter o resultado, e nenhuma conta do núcleo.
- Casos aleatórios de semente fixa e casos degenerados: vértices, retorno-alvo no limite, faces mal condicionadas,
  pesos fixos, alavancagem ativa. Tamanhos pequenos (`n` até cerca de 8), por causa do custo dos racionais.
- A suíte C++ do núcleo sob ASan e UBSan no CI. Hoje só o teste do wrapper roda assim (`cpp.yml`).

## Não-metas

- Mudar `src/`, a API, os bits ou o desempenho. Se o verificador achar um defeito, ele é relatado e corrigido à parte.
- Oferecer o certificado ao usuário da biblioteca.
- A prova mecanizada de `holds_by_bound`, `log` e `hypot`: é a etapa seguinte, com design próprio.

## Anti-metas

- Afrouxar um limite, ou retirar um caso, para o teste passar.
- Um verificador que aceita tudo: ele próprio é testado com resultados adulterados.

## O que é conferido

| Status | Objetivo | O que fica provado |
|---|---|---|
| `OPTIMAL` | todos | a violação exata de cada restrição |
| `OPTIMAL` | todos menos `RISK_PARITY` | um limite superior da distância entre o valor obtido e o ótimo |
| `OPTIMAL` | `RISK_PARITY` | só o resíduo KKT exato: o problema não é convexo, e um ponto KKT pode não ser o mínimo global |
| `INFEASIBLE` | todos | que nenhum ponto cumpre as restrições, fora da zona de arredondamento abaixo |
| `UNBOUNDED` | `MAX_SHARPE`, `MAX_DIVERSIFICATION` | só o necessário: sem alavancagem e com o conjunto factível ilimitado |
| `NOT_CONVERGED` | todos menos `RISK_PARITY` | nada: num caso com solução, é falha do teste |

**Distância ao ótimo.** Os multiplicadores devolvidos dão, por dualidade fraca, um limite inferior do ótimo. Ele vale
mesmo com multiplicadores arredondados: um erro neles só alarga a distância. Onde um peso não tem limite finito, o
resíduo é absorvido pela convexidade estrita (`-1/2 r' G^-1 r`, com `G^-1 r` resolvido em racionais). `MAX_RETURN` usa
o Lagrangiano com o teto de volatilidade ao quadrado, e as duas razões, a forma homogênea de `docs/guide/math.md`.
Raízes quadradas entram como intervalos racionais.

**Exceção documentada.** Com `MAX_RETURN` no teto igual à volatilidade mínima, `lambda_vol` é `-inf` e os outros
multiplicadores são NaN. Ali se confere que o teto está na volatilidade mínima, pelo limite inferior de `MIN_VARIANCE`.

**`INFEASIBLE` tem três zonas.** Seja `v` a menor violação possível das restrições, calculada por um simplex racional:

- `v` até o arredondamento dos dados (poucas unidades de `eps` na escala da linha): `INFEASIBLE` é falha;
- `v` acima da tolerância do solver (`qp::feasibility_tolerance`, `1e-12` relativo): só `INFEASIBLE` é aceito;
- entre os dois: os dois status são aceitos, e o teste conta quantos casos caem ali.

Um simples "factível ou não" não basta. No caso do commit `32a68f7`, o retorno-alvo está `1.7e-17` acima do máximo
exato: o problema é inviável em racionais, e o verificador daria razão ao falso `INFEASIBLE`. Os tetos de volatilidade
não são lineares; ali a inviabilidade é provada pelo limite inferior da variância mínima.

**Limites de aprovação.** Violação: a tolerância do solver. Distância ao ótimo e resíduo KKT: medidos na implementação e
registrados em `docs/guide/validation.md` com o teste que os fixa, como as outras decisões numéricas do projeto.

## Como se sabe que funciona

1. Resultados adulterados são recusados: um peso deslocado, um multiplicador com o sinal trocado, `INFEASIBLE` num
   problema factível.
2. Com a correção de `32a68f7` desfeita localmente, o caso daquele commit falha; com ela, passa. A conferência é feita
   uma vez, e o resultado vai para `validation.md`.
3. O job de sanitizers passa sem supressões. Um erro que ele aponte é relatado antes de qualquer correção.

## Abordagens consideradas

- **Certificar resultados em racionais, nos testes (escolhida).** Independente do núcleo e indiferente a otimizações. Só
  cobre os casos testados.
- **Provar o código do solver (Rocq, Lean, Frama-C).** Cobriria toda entrada, mas o suporte a C++23 é fraco, a prova
  teria de tratar ponto flutuante e tolerâncias medidas, e seria refeita a cada mudança de desempenho.
- **Certificado na API.** Daria a garantia ao usuário, mas amplia um contrato que desde a 1.0 só cresce. O verificador
  dos testes serve de base se isso for desejado depois.

## Decisões deixadas ao construtor

- A divisão em módulos (até 8 por pasta, funções de até 60 linhas e 5 parâmetros, sem `else`, `mypy` estrito).
- O número de casos, para que o verificador some no máximo cerca de um minuto por execução do `pytest`.
- O nível de otimização do job de sanitizers, depois de medir a duração da suíte.
