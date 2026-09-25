
include("parameters_tb.jl")

R0s(β, ϕ) = (β * (Λ / μ) * (γ + μ) * (δ + p_par * μ)) / ((δ + μ) * ((μ + k + d_S) * (γ + μ) - σ * γ * k))

R0r(β, ϕ) = (ϕ * β * (Λ / μ) * (p_par * μ + δ)) / ((δ + μ) * (η + μ + d_R))

# variar ϕ e dar uma olhada no k 

# Cálculo dos autovalores da Jacobiana (acrescentado ϕ na assinatura)
function calcular_autovalores_jacobiana(
    P, β, ϕ
)
    # 1. Desempacotando o ponto de equilíbrio P
    S, Es, Er, Is, Ir, T, R = P 

    # 2. Calculando os termos auxiliares da Jacobiana (J_ij)
    J11 = -β * (Is + ϕ * Ir) - μ
    J14 = -β * S
    J15 = -β * ϕ * S

    J21 = (1 - p_par) * β * Is
    J22 = -(δ + μ + x * β * Is)
    J24 = (1 - p_par) * β * S - x * β * Es

    J31 = (1 - p_par) * ϕ * β * Ir
    J33 = -(δ + μ + x * ϕ * β * Ir)
    J35 = (1 - p_par) * ϕ * β * S - x * ϕ * β * Er

    J41 = p_par * β * Is
    J42 = δ + x * β * Is
    J44 = p_par * β * S + x * β * Es + y * β * R - (k + μ + d_S)
    J46 = σ * γ
    J47 = y * β * Is

    J51 = p_par * ϕ * β * Ir
    J53 = δ + x * ϕ * β * Ir
    J55 = p_par * ϕ * β * S + x * ϕ * β * Er + y * ϕ * β * R - (η + μ + d_R)
    J56 = α * γ
    J57 = y * ϕ * β * Ir

    J64 = k
    J66 = -(γ + μ)

    J74 = -y * β * R
    J75 = η - y * ϕ * β * R
    J76 = (1 - α - σ) * γ
    J77 = -(y * β * Is + y * ϕ * β * Ir + μ)

    # 3. Montando a Matriz Jacobiana J(P)
    J = [
        J11   0.0   0.0   J14   J15   0.0   0.0 ; # dS
        J21   J22   0.0   J24   0.0   0.0   0.0 ; # dEs
        J31   0.0   J33   0.0   J35   0.0   0.0 ; # dEr
        J41   J42   0.0   J44   0.0   J46   J47 ; # dIs
        J51   0.0   J53   0.0   J55   J56   J57 ; # dIr
        0.0   0.0   0.0   J64   0.0   J66   0.0 ; # dT
        0.0   0.0   0.0   J74   J75   J76   J77   # dR
    ]

    # Retornando os autovalores
    return eigvals(J)
end

# Verificação de Estabilidade 
function verificar_estabilidade(autovalores)
    maior_autovalor_real = maximum(real.(autovalores))
    
    if maior_autovalor_real < 0
        return true  # Estável
    else
        return false # Instável
    end
end

function calcular_P0(β, ϕ)
    # Calcula as coordenadas do Equilíbrio Livre da Doença (ELD)
    S0 = Λ / μ
    
    # Monta o vetor P0 na ordem: S, Es, Er, Is, Ir, T, R
    P0 = (S0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    
    # Calcula os limiares R0 para este cenário
    r0s_val = R0s(β, ϕ) 
    r0r_val = R0r(β, ϕ)
    
    # Calcula a matriz Jacobiana e os autovalores para o P0
    valores = calcular_autovalores_jacobiana(P0, β, ϕ)
    
    # Verifica se o ponto é estável
    est = verificar_estabilidade(valores)
    
    # Retorna o ponto, os R0s calculados, os autovalores e o veredito de estabilidade
    return P0, r0s_val, r0r_val, valores, est
end

function calcular_P1(β, ϕ)
    # Calcula o R0r para saber se a cepa resistente consegue sobreviver
    r0r_val = R0r(β, ϕ)
    
    # --- A TRAVA BIOLÓGICA ---
    # Se o R0 da resistente for menor que 1, ela não se estabelece na população.
    if r0r_val < 1.0
        return nothing
    end
    
    # Coeficientes do polinômio
    c0 = -μ * (d_R * μ * (δ + μ) + δ * (η * μ + μ^2 - β * Λ * ϕ) + μ * (η * μ + μ^2 - p_par * β * Λ * ϕ))
    
    c1 = β * ϕ * (-d_R * μ * ((1 + y) * δ + (1 + x + y) * μ) - δ * (η * μ + (1 + y) * μ^2 - y * β * Λ * ϕ) - μ * ((1 + x) * η * μ + (1 + x + y) * μ^2 - (x + p_par * y) * β * Λ * ϕ))
    
    c2 = β^2 * ϕ^2 * (-x * μ * (η + μ) - d_R * (x * μ + y * (δ + μ + x * μ)) - y * (δ * μ + (1 + x) * μ^2 - x * β * Λ * ϕ))

    c3 = -x * y * β^3 * (d_R + μ) * ϕ^3

    # Resolução numérica
    poly = Polynomial([c0, c1, c2, c3])
    
    # Encontra todas as raízes do sistema
    todas_raizes = roots(poly)
    
    # Filtra as raízes para obter apenas valores reais e estritamente positivos (Ir* > 0)
    raizes_positivas = filter(r -> abs(imag(r)) < 1e-10 && real(r) > 0.0, todas_raizes)
    
    if isempty(raizes_positivas)
        return nothing # Se não houver raiz real positiva, o equilíbrio endêmico não existe
    end
    
    # Seleciona a menor raiz positiva viável fisicamente
    # Ir1 = real(minimum(raizes_positivas))
    
    # Calcula o R0s para este cenário
    r0s_val = R0s(β, ϕ)

    P1 = []

    for Ir1 in raizes_positivas
        # Calcula as coordenadas do equilíbrio usando o Ir1 
        S1 = Λ / (β * ϕ * Ir1 + μ)
<<<<<<< HEAD
        Er1 = -((Ir1 * (-1 + p) * β * Λ * ϕ) / ((μ + Ir1 * β * ϕ) * (δ + μ + Ir1 * x * β * ϕ)))
        R1 = (Ir1 * η) / (μ + Ir1 * y * β * ϕ)
=======
        Er1 = ((1 - p_par) * ϕ * β * S1 * Ir1) / (δ + μ + x * ϕ * β * Ir1)
        R1 = (η * Ir1) / (y * ϕ * β * Ir1 + μ)
>>>>>>> cf4be9e89b444008a9c11187d4ec49e9d0dc65a5

        P = (S1, 0.0, Er1, 0.0, Ir1, 0.0, R1)
        
        
        # Calcula a matriz Jacobiana e os autovalores p_parara o P1
        valores = calcular_autovalores_jacobiana(P, β, ϕ)
        
        # Verifica se o ponto é estável
        est = verificar_estabilidade(valores)

        
        push!(P1, (P, r0s_val, r0r_val, valores, est))
    end
    
    
    return  P1
end

function calcular_P2(β, ϕ)
    r0s_val = R0s(β, ϕ)
    r0r_val = R0r(β, ϕ)
    
    # --- TRAVA BIOLÓGICA ---
    if r0s_val < 1.0 || r0r_val < 1.0
        return nothing
    end

    @var Is Ir

    # eq1 dividida por Is (pois Is > 0 na coexistência)
<<<<<<< HEAD
    eq1 = Is * (1 - p) * β * (Is * x * β + δ) * Λ * (γ + μ) * (μ + y * β * (Is + Ir * ϕ)) - 
          Is * (Is * x * β + δ + μ) * (
=======
    eq1 = (1 - p_par) * β * (Is * x * β + δ) * Λ * (γ + μ) * (μ + y * β * (Is + Ir * ϕ)) - 
          (Is * x * β + δ + μ) * (
>>>>>>> cf4be9e89b444008a9c11187d4ec49e9d0dc65a5
              -y * β * (Ir * η * (γ + μ) + Is * k * γ * (1 - α - σ)) * (Is * β + μ + Ir * β * ϕ) - 
              p_par * β * Λ * (γ + μ) * (μ + y * β * (Is + Ir * ϕ)) + 
              (d_S + μ) * (γ + μ) * (Is * β + μ + Ir * β * ϕ) * (μ + y * β * (Is + Ir * ϕ)) + 
              k * (γ + μ - γ * σ) * (Is * β + μ + Ir * β * ϕ) * (μ + y * β * (Is + Ir * ϕ))
          )

    # eq2 dividida por Ir (pois Ir > 0 na coexistência)
<<<<<<< HEAD
   eq2 = Ir * (1 - p) * β * (Ir * ϕ * x * β + δ) * Λ * (γ + μ) * ϕ * (μ + y * β * (Is + Ir * ϕ)) - 
=======
    eq2 = (1 - p_par) * β * (Ir * ϕ * x * β + δ) * Λ * (γ + μ) * ϕ * (μ + y * β * (Is + Ir * ϕ)) - 
>>>>>>> cf4be9e89b444008a9c11187d4ec49e9d0dc65a5
          (δ + μ + Ir * x * β * ϕ) * (
              -Ir * y * β * (Ir * η * (γ + μ) + Is * k * γ * (1 - α - σ)) * ϕ * (Is * β + μ + Ir * β * ϕ) - 
              Ir * p_par * β * Λ * (γ + μ) * ϕ * (μ + y * β * (Is + Ir * ϕ)) - 
              Is * k * α * γ * (Is * β + μ + Ir * β * ϕ) * (μ + y * β * (Is + Ir * ϕ)) + 
              Ir * (γ + μ) * (d_R + η + μ) * (Is * β + μ + Ir * β * ϕ) * (μ + y * β * (Is + Ir * ϕ))
          )

    resultado = HomotopyContinuation.solve([eq1, eq2]; show_progress=false)
    todas_solucoes = real_solutions(resultado)

    # Filtra pares estritamente positivos (Is > 1e-5 e Ir > 1e-5) para evitar falso P1
    solucoes_positivas = filter(sol -> sol[1] > 1e-5 && sol[2] > 1e-5, todas_solucoes)

    if isempty(solucoes_positivas)
        return nothing
    end

    # Lista para armazenar TODOS os pontos P2 válidos
    pontos_P2 = []

    for sol in solucoes_positivas
        Is2, Ir2 = sol[1], sol[2]

        A = Is2 * β + μ + Ir2 * β * ϕ
        A2 = μ + y * β * (Is2 + Ir2 * ϕ)

<<<<<<< HEAD
        S2  = Λ / (Is2 * β + μ + Ir2 * β * ϕ)
=======
        S2  = Λ / A_denom
        Es2 = ((1 - p_par) * β * S2 * Is2) / (δ + μ + x * β * Is2)
        Er2 = ((1 - p_par) * ϕ * β * S2 * Ir2) / (δ + μ + x * ϕ * β * Ir2)
>>>>>>> cf4be9e89b444008a9c11187d4ec49e9d0dc65a5
        T2  = (Is2 * k) / (γ + μ)
        R2  = (Ir2 * η * (γ + μ) - Is2 * k * γ * (-1 + α + σ)) / ((γ + μ) * (μ + y * β * (Is2 + Ir2 * ϕ)))
        Es2 = (Is2 * ((d_S + μ) * (γ + μ) * A * A2 + k * (γ + μ - γ * σ) * A * A2 - p * β * Λ * (γ + μ) * A2 - y * β * A * (Ir2 * η * (γ + μ) + Is2 * k * γ * (1 - α - σ)))) / ((γ + μ) * A * A2 * (Is2 * x * β + δ))
        Er2 = (Ir2 * (d_R + η + μ) * A2 * A * (γ + μ) - Ir2 * p * β * Λ * ϕ * A2 * (γ + μ) - Ir2 * y * β * A * (Ir2 * η * (γ + μ) + Is2 * k * γ * (1 - α - σ)) * ϕ - Is2 * k * α * γ * A * A2) / ((γ + μ) * A * A2 * (δ + Ir2 * x * β * ϕ))

        P2 = (S2, Es2, Er2, Is2, Ir2, T2, R2)

        valores = calcular_autovalores_jacobiana(P2, β, ϕ)
        est = verificar_estabilidade(valores)

        push!(pontos_P2, (P2, r0s_val, r0r_val, valores, est))
    end

    # Se houver apenas 1 solução, retorna a tupla direta. Se houver mais, retorna a lista.
    return pontos_P2
end




 ######################################################


# Função Gerente: decide se itera ou se salva direto
function adicionar_resultado!(df, nome_ponto, β, ϕ, resultado)
    if isnothing(resultado)
        return
    end
    
    # Se o retorno for uma lista/vetor, percorre cada equilíbrio
    if resultado isa Vector
        for res in resultado
            extrair_e_salvar!(df, nome_ponto, β, ϕ, res)
        end
    else
        # Se for uma Tupla única (como em P0)
        extrair_e_salvar!(df, nome_ponto, β, ϕ, resultado)
    end
end

# Função Operária: desempacota o pacote individual e joga no DataFrame
function extrair_e_salvar!(df, nome_ponto, β, ϕ, res)
    # res é a tupla: (ponto_7_comp, r0s_val, r0r_val, autovalores, estabilidade)
    ponto, r0s_val, r0r_val, autovalores, est = res

    # Descompacta as coordenadas do modelo 
    S, Es, Er, Is, Ir, T, R = ponto

    # Adiciona a linha respeitando a ordem das colunas do DataFrame 
    push!(df, [
        β, ϕ, nome_ponto, 
        S, Es, Er, Is, Ir, T, R, 
        r0s_val, r0r_val, est
    ])
end