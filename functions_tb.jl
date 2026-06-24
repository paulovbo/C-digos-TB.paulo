using LinearAlgebra

function calcular_autovalores_jacobiana(P, beta)
    # Ponto de equilibrio desempacotado
    S, Es, Er, Is, Ir, T, R = P

    # Usando o beta local passado pela função e as demais constantes globais
    J11 = -beta * (Is + ϕ * Ir) - μ
 
    J22 = -(δ + μ + x * beta * Is)
    J24 = (1 - p) * beta * S - x * beta * Es

    J33 = -(δ + μ + x * ϕ * beta * Ir)
    J35 = (1 - p) * ϕ * beta * S - x * ϕ * beta * Er

    J44 = p * beta * S + x * beta * Es + y * beta * R - (k + μ + d_S)

    J53 = δ + x * ϕ * beta * Ir
    J55 = p * ϕ * beta * S + x * ϕ * beta * Er + y * ϕ * beta * R - (η + μ + d_R)

    J75 = η - y * ϕ * beta * R
    J77 = -(y * beta * Is + y * ϕ * beta * Ir + μ)
  
    # Montando a Matriz Jacobiana 7x7
    J = [
        J11              0.0              0.0              -beta*S       -ϕ*beta*S      0.0            0.0;
        (1-p)*beta*Is    J22              0.0              J24           0.0            0.0            0.0;
        (1-p)*ϕ*beta*Ir  0.0              J33              0.0           J35            0.0            0.0;
        p*beta*Is        δ + x*beta*Is    0.0              J44           0.0            σ*γ            y*beta*Is;
        p*ϕ*beta*Ir      0.0              J53              0.0           J55            α*γ            y*ϕ*beta*Ir;
        0.0              0.0              0.0              k             0.0            -(γ + μ)       0.0;
        0.0              0.0              0.0              -y*beta*R     J75            (1-α-σ)*γ      J77
    ]

    return eigvals(J)
end

function verificar_estabilidade(autovalores)
    maior_autovalor_real = maximum(real.(autovalores))
    if maior_autovalor_real < 0
        return true  # Estável!
    else
        return false # Instável!
    end
end

function calcular_P0(beta)
    r0_val = calcular_R0(beta)
   
    if Λ <= 0.0 || μ <= 0.0
        return nothing
    end
    
    S0  = Λ / μ  
    P0 = [S0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    
    # CORREÇÃO: Nome corrigido para 'calcular_autovalores_jacobiana'
    valores = calcular_autovalores_jacobiana(P0, beta)
    est = verificar_estabilidade(valores)
    
    return P0, r0_val, valores, est
end

function calcular_P1(beta)
    fração_ativa_resistente = p + ((1 - p) * δ) / (δ + μ)
    r0_resistente = (ϕ * beta * fração_ativa_resistente) / (η + μ + d_R)
    
    if r0_resistente <= 1.0
        return nothing
    end
    
    Ir_star = (μ * (r0_resistente - 1.0)) / (ϕ * beta + (η + μ + d_R))
    
    S1  = Λ / (ϕ * beta * Ir_star + μ) 
    Er1 = ((1 - p) * ϕ * beta * S1 * Ir_star) / (δ + μ + x * ϕ * beta * Ir_star)
    Ir1 = Ir_star
    R1  = (η * Ir_star) / (y * ϕ * beta * Ir_star + μ)
    
    P1 = [S1, 0.0, Er1, 0.0, Ir1, 0.0, R1]
    
    # CORREÇÃO: Nome corrigido para 'calcular_autovalores_jacobiana'
    valores = calcular_autovalores_jacobiana(P1, beta)
    est = verificar_estabilidade(valores)
    
    return P1, r0_resistente, valores, est
end