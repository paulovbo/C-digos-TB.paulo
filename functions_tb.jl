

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
    # 1. Calcula as coordenadas do Equilíbrio Livre da Doença (ELD)
    S0 = Λ / μ
    
    # Monta o vetor P0 na ordem: S, Es, Er, Is, Ir, T, R
    P0 = (S0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    
    # 2. Calcula os limiares R0 para este cenário
    r0s_val = R0s(β) 
    r0r_val = R0r(β)
    
    # 3. Calcula a matriz Jacobiana e os autovalores para o P0
    valores = calcular_autovalores_jacobiana(P0, β)
    
    # 4. Verifica se o ponto é estável
    est = verificar_estabilidade(valores)
    
    # Retorna o ponto, os R0s calculados, os autovalores e o veredito de estabilidade
    return P0, r0s_val, r0r_val, valores, est
end

function calcular_P1(β)
    # 1. Calcula o R0r para saber se a cepa resistente consegue sobreviver
    r0r_val = R0r(β)
    
    # --- A TRAVA BIOLÓGICA ---
    # Se o R0 da resistente for menor que 1, ela não se estabelece na população.
    if r0r_val < 1.0
        return nothing
    end
    
    # 2. Coeficientes do polinômio
    c0 = -μ * (d_R * μ * (δ + μ) + δ * (η * μ + μ^2 - β * Λ * ϕ) + μ * (η * μ + μ^2 - p * β * Λ * ϕ))
    
    c1 = β * ϕ * (-d_R * μ * ((1 + y) * δ + (1 + x + y) * μ) - δ * (η * μ + (1 + y) * μ^2 - y * β * Λ * ϕ) - μ * ((1 + x) * η * μ + (1 + x + y) * μ^2 - (x + p * y) * β * Λ * ϕ))
    
    c2 = β^2 * ϕ^2 * (-x * μ * (η + μ) - d_R * (x * μ + y * (δ + μ + x * μ)) - y * (δ * μ + (1 + x) * μ^2 - x * β * Λ * ϕ))

    c3 = -x * y * β^3 * (d_R + μ) * ϕ^3

    # 3. Resolução numérica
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

    # 4. Calcula as coordenadas do equilíbrio usando o Ir1 (CORRIGIDO)
    S1 = Λ / (β * ϕ * Ir1 + μ)
    Er1 = ((1 - p) * ϕ * β * S1 * Ir1) / (δ + μ + x * ϕ * β * Ir1)
    R1 = (η * Ir1) / (y * ϕ * β * Ir1 + μ)

    # Monta o vetor P1 (S, Es, Er, Is, Ir, T, R)
    P1 = (S1, 0.0, Er1, 0.0, Ir1, 0.0, R1)
    
    # 4. Calcula o R0s para este cenário
    r0s_val = R0s(β)
    
    # 5. Calcula a matriz Jacobiana e os autovalores para o P1
    valores = calcular_autovalores_jacobiana(P1, β)
    
    # 6. Verifica se o ponto é estável
    est = verificar_estabilidade(valores)
    
    return P1, r0s_val, r0r_val, valores, est
end

using Roots 

function calcular_P2(β)
    limite_superior = Λ / μ # População máxima possível
    
    # 1. Função interna pra tentar zerar variando apenas Is_val
    function equacao_para_zerar(Is_val)
        
        A2 = -y * β^2 * (Is_val * x * β + δ + μ) * ϕ * (-γ * η - η * μ + μ * (d_S + k + μ) * ϕ + γ * (d_S + k + μ - k * σ) * ϕ)
        
        A1 = β * (-μ * (δ + μ) * ((d_S + k + μ) * (γ + μ) - k * γ * σ) * ϕ + 
             y * (γ * η * μ * (δ + μ) + γ * (β * Λ * (δ + p * μ) - μ * (δ + μ) * (d_S + k + μ - k * σ)) * ϕ + 
             μ * (η * μ * (δ + μ) - μ * (d_S + k + μ) * (δ + μ) * ϕ + β * Λ * (δ + p * μ) * ϕ)) + 
             Is_val^2 * x * y * β^2 * (μ * (η - 2 * (d_S + k + μ) * ϕ) + γ * (η - (2 * d_S + k + k * α + 2 * μ - k * σ) * ϕ)) + 
             Is_val * β * (-x * μ * ((d_S + k + μ) * (γ + μ) - k * γ * σ) * ϕ + 
             y * (γ * η * (δ + μ + x * μ) + η * μ * (δ + μ + x * μ) + μ * (x * β * Λ - (d_S + k + μ) * (2 * δ + (2 + x) * μ)) * ϕ - 
             γ * (2 * d_S * δ - x * β * Λ + d_S * (2 + x) * μ + 2 * δ * μ + (2 + x) * μ^2 + 
             k * (δ + α * δ + μ + x * μ + α * μ - (δ + μ + x * μ) * σ)) * ϕ)))
        
        A0 = -d_S * (Is_val * β + μ) * (Is_val * y * β + μ) * (γ + μ) * (Is_val * x * β + δ + μ) - 
             Is_val^3 * x * y * β^3 * (μ * (γ + μ) + k * (α * γ + μ)) + 
             Is_val * β * (-μ * (γ + μ) * (-x * β * Λ + (k + μ) * (δ + μ + x * μ)) + 
             y * (β * Λ * (γ + μ) * (δ + p * μ) - μ * (δ + μ) * (k * α * γ + (k + γ) * μ + μ^2)) + 
             k * γ * μ * (δ + μ + x * μ) * σ) + 
             μ * (β * Λ * (γ + μ) * (δ + p * μ) + μ * (δ + μ) * (-((k + μ) * (γ + μ)) + k * γ * σ)) - 
             Is_val^2 * β^2 * ((γ + μ) * (-x * y * β * Λ + x * (1 + y) * μ^2 + y * μ * (δ + μ)) + 
             k * (y * (α * γ + μ) * (δ + μ + x * μ) + x * μ * (γ + μ - γ * σ)))
             
        # Correção 2: Evita divisão por zero se A2 for nulo ou muito próximo de zero
        if abs(A2) < 1e-12
            return 1e5
        end

        Δ = A1^2 - 4 * A2 * A0
        if Δ < 0
            return 1e5 # Sem raiz real
        end
        
        # Correção 6: Seleção robusta e consistente da raiz física de Ir
        Ir1 = (-A1 + sqrt(Δ)) / (2 * A2)
        Ir2 = (-A1 - sqrt(Δ)) / (2 * A2)
        
        Ir_val = -1.0
        # Priorizamos a raiz que esteja dentro do limite físico da população [0, limite_superior]
        if 0 < Ir1 < limite_superior
            Ir_val = Ir1
        elseif 0 < Ir2 < limite_superior
            Ir_val = Ir2
        end
        
        if Ir_val <= 0
            return 1e5 # Ambas são negativas ou biologicamente impossíveis
        end
        
        # Coeficientes do polinômio
        coef4 = -x * y * β^3 * (d_R + μ) * (γ + μ) * ϕ^3
        coef3 = -β^2 * ϕ^2 * (d_R * (γ + μ) * (2 * Is_val * x * y * β + y * δ + (x + y + x * y) * μ) + (γ + μ) * (x * μ * (η + μ) + y * μ * (δ + μ + x * μ) - x * y * β * Λ * ϕ) + Is_val * x * y * β * ((γ + μ) * (η + 2 * μ) + k * γ * (-1 + σ) * ϕ))
        coef2 = β * ϕ * (-d_R * (γ + μ) * (Is_val * y * β * (Is_val * x * β + 2 * δ) + (Is_val * (x + (2 + x) * y) * β + δ + y * δ) * μ + (1 + x + y) * μ^2) + (γ + μ) * (μ * (-δ * (η + μ + y * μ) - μ * ((1 + x) * η + (1 + x + y) * μ)) + β * Λ * (x * μ + y * (δ + p * μ)) * ϕ) + Is_val * β * (-((γ + μ) * (x * μ * (η + μ) + y * δ * (η + 2 * μ) + y * μ * ((1 + x) * η + (2 + x) * μ))) + (x * y * β * Λ * (γ + μ) + k * γ * (x * α * μ - y * (δ + μ + x * μ) * (-1 + σ))) * ϕ) + Is_val^2 * x * y * β^2 * (-((γ + μ) * (η + μ)) + k * γ * (1 + α - σ) * ϕ))
        coef1 = -d_R * (Is_val * β + μ) * (Is_val * y * β + μ) * (γ + μ) * (δ + μ) - (Is_val * β + μ) * (Is_val * y * β + μ) * (γ + μ) * (δ + μ) * (η + μ) + β * (Is_val^3 * k * x * y * α * β^2 * γ + Λ * μ * (γ + μ) * (δ + p * μ) + Is_val * (y * β * Λ * (γ + μ) * (δ + p * μ) + k * α * γ * μ * (δ + μ + x * μ) - k * y * γ * μ * (δ + μ) * (-1 + σ)) + Is_val^2 * k * β * γ * (x * α * μ + y * (δ + α * δ + μ + α * μ + x * α * μ - (δ + μ) * σ))) * ϕ
        coef0 = Is_val * k * α * γ * (Is_val * β + μ) * (Is_val * y * β + μ) * (δ + μ)
        
        # Calcula o resíduo
        residuo = coef4 * Ir_val^4 + coef3 * Ir_val^3 + coef2 * Ir_val^2 + coef1 * Ir_val + coef0
        
        return residuo
    end

    try
        # Garantir mudança de sinal antes de chamar find_zero (evita travar o solver)
        f_min = equacao_para_zerar(1e-8)
        f_max = equacao_para_zerar(limite_superior)
        
        if f_min * f_max > 0
            # Se não há mudança de sinal, o método de bisseção não consegue encontrar raiz.
            return nothing 
        end
        
        # O solver busca o Is_final perfeito
        Is_final = find_zero(equacao_para_zerar, (1e-8, limite_superior))
        
        # Recalcula as variáveis finais usando a mesma lógica robusta de raízes
        A2_f = -y * β^2 * (Is_final * x * β + δ + μ) * ϕ * (-γ * η - η * μ + μ * (d_S + k + μ) * ϕ + γ * (d_S + k + μ - k * σ) * ϕ)
        A1_f = β * (-μ * (δ + μ) * ((d_S + k + μ) * (γ + μ) - k * γ * σ) * ϕ + y * (γ * η * μ * (δ + μ) + γ * (β * Λ * (δ + p * μ) - μ * (δ + μ) * (d_S + k + μ - k * σ)) * ϕ + μ * (η * μ * (δ + μ) - μ * (d_S + k + μ) * (δ + μ) * ϕ + β * Λ * (δ + p * μ) * ϕ)) + Is_final^2 * x * y * β^2 * (μ * (η - 2 * (d_S + k + μ) * ϕ) + γ * (η - (2 * d_S + k + k * α + 2 * μ - k * σ) * ϕ)) + Is_final * β * (-x * μ * ((d_S + k + μ) * (γ + μ) - k * γ * σ) * ϕ + y * (γ * η * (δ + μ + x * μ) + η * μ * (δ + μ + x * μ) + μ * (x * β * Λ - (d_S + k + μ) * (2 * δ + (2 + x) * μ)) * ϕ - γ * (2 * d_S * δ - x * β * Λ + d_S * (2 + x) * μ + 2 * δ * μ + (2 + x) * μ^2 + k * (δ + α * δ + μ + x * μ + α * μ - (δ + μ + x * μ) * σ)) * ϕ)))
        A0_f = -d_S * (Is_final * β + μ) * (Is_final * y * β + μ) * (γ + μ) * (Is_final * x * β + δ + μ) - Is_final^3 * x * y * β^3 * (μ * (γ + μ) + k * (α * γ + μ)) + Is_final * β * (-μ * (γ + μ) * (-x * β * Λ + (k + μ) * (δ + μ + x * μ)) + y * (β * Λ * (γ + μ) * (δ + p * μ) - μ * (δ + μ) * (k * α * γ + (k + γ) * μ + μ^2)) + k * γ * μ * (δ + μ + x * μ) * σ) + μ * (β * Λ * (γ + μ) * (δ + p * μ) + μ * (δ + μ) * (-((k + μ) * (γ + μ)) + k * γ * σ)) - Is_final^2 * β^2 * ((γ + μ) * (-x * y * β * Λ + x * (1 + y) * μ^2 + y * μ * (δ + μ)) + k * (y * (α * γ + μ) * (δ + μ + x * μ) + x * μ * (γ + μ - γ * σ)))
        
        # Correção 3: Evita divisão por zero no cálculo final do Ir_final
        if abs(A2_f) < 1e-12
            return nothing
        end

        # Verifica o discriminante final antes de calcular a raiz quadrada
        Δ_f = A1_f^2 - 4 * A2_f * A0_f
        if Δ_f < 0
            return nothing
        end
        
        Ir1_f = (-A1_f + sqrt(Δ_f)) / (2 * A2_f)
        Ir2_f = (-A1_f - sqrt(Δ_f)) / (2 * A2_f)
        
        Ir_final = -1.0
        if 0 < Ir1_f < limite_superior
            Ir_final = Ir1_f
        elseif 0 < Ir2_f < limite_superior
            Ir_final = Ir2_f
        end

        if Ir_final <= 0
            return nothing
        end
        
        # Reconstrói o ponto de equilíbrio P2 completo
        S2 = Λ / (β * (Is_final + ϕ * Ir_final) + μ)
        Es2 = ((1 - p) * β * S2 * Is_final) / (δ + μ + x * β * Is_final)
        Er2 = ((1 - p) * ϕ * β * S2 * Ir_final) / (δ + μ + x * ϕ * β * Ir_final)
        T2 = (k * Is_final) / (γ + μ)
        R2 = (((1 - α - σ) * γ * T2) + (η * Ir_final)) / (y * β * Is_final + y * ϕ * β * Ir_final + μ)
        
        P2 = (S2, Es2, Er2, Is_final, Ir_final, T2, R2)
        
        # Calcula estabilidade e limites
        r0s_val = R0s(β)
        r0r_val = R0r(β)
        valores = calcular_autovalores_jacobiana(P2, β)
        est = verificar_estabilidade(valores)
        
        return P2, r0s_val, r0r_val, valores, est

        catch e
        # Correção 7: Não esconde erros graves de programação no desenvolvimento
        if e isa UndefVarError || e isa MethodError || e isa SyntaxError
            @error "Erro crítico detectado no código:" exception=(e, catch_backtrace())
            rethrow(e)
        end
        return nothing # Retorna nothing para erros matemáticos esperados de convergência
    end
end