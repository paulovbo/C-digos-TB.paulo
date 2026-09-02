

#include("parameters_tb.jl")
include("functions_tb.jl")

##
using DataFrames
using XLSX

# Definição dos parâmetros de teste para o cenário
beta_teste = 15.0
phi_teste  = 0.7

# Cálculo dos pontos de equilíbrio do modelo
p0_res = calcular_P0(beta_teste, phi_teste)
p1_res = calcular_P1(beta_teste, phi_teste)
p2_res = calcular_P2(beta_teste, phi_teste)




p1_res[1][1] # ponto de equilibrio da primeira raiz
p1_res[1][2] # Rs
p1_res[1][3] # Rr
p1_res[1][4] # Autovalores
p1_res[1][5] # estabilidade

p2_res[1][1] # ponto de equilibrio da primeira raiz
p2_res[1][2] # Rs
p2_res[1][3] # Rr
p2_res[1][4] # Autovalores
p2_res[1][5] # estabilidade


# Compartimentos das variáveis de estado 
nomes = [:S, :Es, :Er, :Is, :Ir, :T, :R]

dfs = DataFrame[]

# Montagem de P0
df_p0 = DataFrame([p0_res[1]], nomes)
df_p0.estabilidade .= Int(p0_res[5])
df_p0.ponto .= "P0"
df_p0.R0s .= p0_res[2]
df_p0.R0r .= p0_res[3]
push!(dfs, df_p0)

# Montagem de P1 (se existir)
if !isnothing(p1_res)
    df_p1 = DataFrame([p1_res[1]], nomes)
    df_p1.estabilidade .= Int(p1_res[5])
    df_p1.ponto .= "P1"
    df_p1.R0s .= p1_res[2]
    df_p1.R0r .= p1_res[3]
    push!(dfs, df_p1)
end

# Montagem de P2 (se existir)
if !isnothing(p2_res)
    # Garante o tratamento correto caso haja 1 ponto (tupla) ou múltiplos pontos (vetor)
    pontos_p2 = p2_res isa Vector ? p2_res : [p2_res]
    
    for item in pontos_p2
        df_p2 = DataFrame([item[1]], nomes)
        df_p2.estabilidade .= Int(item[5])
        df_p2.ponto .= "P2"
        df_p2.R0s .= item[2]
        df_p2.R0r .= item[3]
        push!(dfs, df_p2)
    end
end

# Unificação dos DataFrames
df_total = vcat(dfs...)

# Adição dos parâmetros testados ao DataFrame
df_total.beta .= beta_teste
df_total.phi  .= phi_teste

# Organização e reordenação das colunas
cols_no_inicio = [:beta, :phi, :R0s, :R0r, :ponto, :estabilidade]
select!(df_total, cols_no_inicio, Not(cols_no_inicio))

# Exportação dos resultados em arquivo Excel
XLSX.writetable("resultados_modelo_TB.xlsx", df_total, sheetname="Resultados", overwrite=true)


## ------------------------------


betas = collect(0.5:0.5:20.0)
phis = collect(0.1:0.1:2.0)


colunas = [
    :b1, :b5, :Ponto, 
    :A, :Aw, :I, :Iw, :F, :Fw, :M, :Mw, :MT, 
    :Q_val, :Estavel, :Origem
]

# 2. Inicialize o DataFrame vazio com os tipos (opcional, mas bom)
df_equilibrios = DataFrame([col => Any[] for col in colunas])


for β in betas
    for ϕ in phis

        # Cálculo dos pontos de equilíbrio do modelo
        p0_res = calcular_P0(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P0", β, ϕ, p0_res)

        p1_res = calcular_P1(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P1", β, ϕ, p1_res)
        
        p2_res = calcular_P2(β, ϕ)
        adicionar_resultado!(df_equilibrios, "P2", β, ϕ, p2_res)

    end
end
