

R0s(β) = (β * (Λ / μ) * (γ + μ) * (δ + p * μ)) / ((δ + μ) * ((μ + k + d_S) * (γ + μ) - σ * γ * k))

R0r(β) = (ϕ * β * (Λ / μ) * (p * μ + δ)) / ((δ + μ) * (η + μ + d_R))


function calcular_autovalores_jacobiana(
    P, β
)
    # 1. Desempacotando o ponto de equilíbrio P
    S, Es, Er, Is, Ir, T, R = P 

    # 2. Calculando os termos auxiliares da Jacobiana (J_ij)
    J11 = -β * (Is + ϕ * Ir) - μ
    J14 = -β * S
    J15 = -β * ϕ * S

    J21 = (1 - p) * β * Is
    J22 = -(δ + μ + x * β * Is)
    J24 = (1 - p) * β * S - x * β * Es

    J31 = (1 - p) * ϕ * β * Ir
    J33 = -(δ + μ + x * ϕ * β * Ir)
    J35 = (1 - p) * ϕ * β * S - x * ϕ * β * Er

    J41 = p * β * Is
    J42 = δ + x * β * Is
    J44 = p * β * S + x * β * Es + y * β * R - (k + μ + d_S)
    J46 = σ * γ
    J47 = y * β * Is

    J51 = p * ϕ * β * Ir
    J53 = δ + x * ϕ * β * Ir
    J55 = p * ϕ * β * S + x * ϕ * β * Er + y * ϕ * β * R - (η + μ + d_R)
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

    # 4. Retornando os autovalores
    return eigvals(J)
end

function verificar_estabilidade(autovalores)
    # Pega o maior valor da parte real entre todos os autovalores
    maior_autovalor_real = maximum(real.(autovalores))
    
    if maior_autovalor_real < 0
        return true  # Estável
    else
        return false # Instável
    end
end

function calcular_P0(β)
    # Calcula as coordenadas do Equilíbrio Livre da Doença (ELD)
    S0 = Λ / μ
    
    # Monta o vetor P0 na ordem: S, Es, Er, Is, Ir, T, R
    P0 = (S0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    
    # Calcula os limiares R0 para este cenário
    r0s_val = R0s(β) 
    r0r_val = R0r(β)
    
    # Calcula a matriz Jacobiana e os autovalores para o P0
    valores = calcular_autovalores_jacobiana(P0, β)
    
    # Verifica se o ponto é estável
    est = verificar_estabilidade(valores)
    
    # Retorna o ponto, os R0s calculados, os autovalores e o veredito de estabilidade
    return P0, r0s_val, r0r_val, valores, est
end

function calcular_P1(β)
    # Calcula o R0r para saber se a cepa resistente consegue sobreviver
    r0r_val = R0r(β)
    
    # --- A TRAVA BIOLÓGICA ---
    # Se o R0 da resistente for menor que 1, ela não se estabelece na população.
    if r0r_val < 1.0
        return nothing
    end
    
    # Coeficientes do polinômio
    c0 = -μ * (d_R * μ * (δ + μ) + δ * (η * μ + μ^2 - β * Λ * ϕ) + μ * (η * μ + μ^2 - p * β * Λ * ϕ))
    
    c1 = β * ϕ * (-d_R * μ * ((1 + y) * δ + (1 + x + y) * μ) - δ * (η * μ + (1 + y) * μ^2 - y * β * Λ * ϕ) - μ * ((1 + x) * η * μ + (1 + x + y) * μ^2 - (x + p * y) * β * Λ * ϕ))
    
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
    Ir1 = real(minimum(raizes_positivas))

    # Calcula as coordenadas do equilíbrio usando o Ir1 
    S1 = Λ / (β * ϕ * Ir1 + μ)
    Er1 = ((1 - p) * ϕ * β * S1 * Ir1) / (δ + μ + x * ϕ * β * Ir1)
    R1 = (η * Ir1) / (y * ϕ * β * Ir1 + μ)

    # Monta o vetor P1 (S, Es, Er, Is, Ir, T, R)
    P1 = (S1, 0.0, Er1, 0.0, Ir1, 0.0, R1)
    
    # Calcula o R0s para este cenário
    r0s_val = R0s(β)
    
    # Calcula a matriz Jacobiana e os autovalores para o P1
    valores = calcular_autovalores_jacobiana(P1, β)
    
    # Verifica se o ponto é estável
    est = verificar_estabilidade(valores)
    
    return P1, r0s_val, r0r_val, valores, est
end

using Roots 
using Roots # Certifique-se de ter o pacote instalado

function calcular_P2(β)
    # --- TRAVA BIOLÓGICA DUPLA ---
    r0s_val = R0s(β)
    r0r_val = R0r(β)

    if r0s_val <= 1.0 || r0r_val <= 1.0
        return nothing
    end

    limite_superior = Λ / μ

    # FUNÇÃO INTERNA DE RESÍDUO PARA ENCONTRAR Is ---
    function residuo_Is(Is_val)
        # Coeficientes do polinômio de Ir em função de Is_val (Sua Equação 1)
        coef0 = -d_S * (Is_val * y * β + μ) * (γ + μ) * (Is_val * x * β + δ + μ) - 
                μ * (γ + μ) * (β^2 * (-1 + p) * p * δ + k * (δ + μ) + μ * (δ + μ)) - 
                Is_val^2 * x * y * β^2 * (μ * (γ + μ) + k * (μ + γ * (α + σ + β * (-1 + p) * σ))) - 
                Is_val * β * (β^2 * (-1 + p) * p * y * δ * (γ + μ) + μ * (γ + μ) * (x * μ + y * (δ + μ)) + β * k * (-1 + p) * x * γ * μ * σ + k * (x * μ * (γ + μ) + y * (δ + μ) * (μ + γ * (α + σ))))
        
        coef1 = y * β * (Is_val * x * β * (η * (γ + μ) - ((d_S + k + μ) * (γ + μ) + β * k * (-1 + p) * γ * σ) * ϕ) + (γ + μ) * (μ * (η - (d_S + k + μ) * ϕ) + δ * (η - (d_S + k + β^2 * (-1 + p) * p + μ) * ϕ)))

        if abs(coef1) < 1e-14
            return 1e5
        end

        # Calcula Ir a partir de Is_val
        Ir_val = -coef0 / coef1

        # Trava para manter Ir em limites biologicamente aceitáveis
        if Ir_val <= 0.0 || Ir_val > limite_superior
            return 1e5
        end

        # Coeficientes do Polinômio de Is usando Ir_val 
        coef0_Is = -((γ + μ) * (δ * η * μ + d_R * (δ + μ + Ir_val * x * β * ϕ) * (μ + Ir_val * y * β * ϕ) + μ * (μ + Ir_val * x * β * ϕ) * (η + μ + Ir_val * y * β * ϕ) + δ * (μ + Ir_val * y * β * ϕ) * (μ + β^2 * (-1 + p) * p * ϕ^2)))

        coef1_Is = -β * (y * (γ + μ) * (δ + μ) * (η + μ) + y * (Ir_val * x * β * (γ + μ) * (η + μ) + k * γ * (δ + μ) * (-1 + α + σ)) * ϕ + (β * (-1 + p) * (k * x * α * γ * μ + β * p * y * δ * (γ + μ)) + Ir_val * k * x * y * β * γ * (-1 + α + σ)) * ϕ^2 + β * Ir_val * k * (-1 + p) * x * y * α * β * γ * ϕ^3 + d_R * y * (γ + μ) * (δ + μ + Ir_val * x * β * ϕ))

        coef2_Is = -β^3 * k * (-1 + p) * x * y * α * γ * ϕ^2

        # Retorna o resíduo da equação quadrática em Is_val
        return coef2_Is * Is_val^2 + coef1_Is * Is_val + coef0_Is
    end

    # --- SOLUÇÃO NUMÉRICA DO SISTEMA ---
    try
        # Checa mudança de sinal no intervalo viável de infectados
        f_min = residuo_Is(1e-8)
        f_max = residuo_Is(limite_superior)

        if f_min * f_max > 0
            return nothing # Sem raiz no intervalo físico
        end

        # Encontra o valor exato de Is
        Is = find_zero(residuo_Is, (1e-8, limite_superior))

        # Recalcula Ir com o Is final obtido
        c0_f = -d_S * (Is * y * β + μ) * (γ + μ) * (Is * x * β + δ + μ) - 
               μ * (γ + μ) * (β^2 * (-1 + p) * p * δ + k * (δ + μ) + μ * (δ + μ)) - 
               Is^2 * x * y * β^2 * (μ * (γ + μ) + k * (μ + γ * (α + σ + β * (-1 + p) * σ))) - 
               Is * β * (β^2 * (-1 + p) * p * y * δ * (γ + μ) + μ * (γ + μ) * (x * μ + y * (δ + μ)) + β * k * (-1 + p) * x * γ * μ * σ + k * (x * μ * (γ + μ) + y * (δ + μ) * (μ + γ * (α + σ))))
        
        c1_f = y * β * (Is * x * β * (η * (γ + μ) - ((d_S + k + μ) * (γ + μ) + β * k * (-1 + p) * γ * σ) * ϕ) + (γ + μ) * (μ * (η - (d_S + k + μ) * ϕ) + δ * (η - (d_S + k + β^2 * (-1 + p) * p + μ) * ϕ)))

        Ir = -c0_f / c1_f

        if Ir <= 0.0
            return nothing
        end

        # --- RECONSTRUÇÃO COMPLETA DO PONTO DE EQUILÍBRIO P2 ---
        S2  = Λ / (β * (Is + ϕ * Ir) + μ)
        Es2 = ((1 - p) * β * S2 * Is) / (δ + μ + x * β * Is)
        Er2 = ((1 - p) * ϕ * β * S2 * Ir) / (δ + μ + x * ϕ * β * Ir)
        T2  = (k * Is) / (γ + μ)
        R2  = (((1 - α - σ) * γ * T2) + η * Ir) / (y * β * Is + y * ϕ * β * Ir + μ)

        P2 = (S2, Es2, Er2, Is, Ir, T2, R2)

        # Matriz Jacobiana e Estabilidade
        valores = calcular_autovalores_jacobiana(P2, β)
        est = verificar_estabilidade(valores)

        return P2, r0s_val, r0r_val, valores, est

    catch e
        return nothing
    end
end