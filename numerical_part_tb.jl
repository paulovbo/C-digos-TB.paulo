

include("parameters_tb.jl")
include("functions_tb.jl")

##


beta_teste = 2.5

P0 = calcular_P0(beta_teste)
P1 = calcular_P1(beta_teste)
P2 = calcular_P2(beta_teste)
nomes = [:S, :Es, :Er, :Is, :Ir, :T, :R]

#DataFrame

# Ponto P0 (Livre de Doença) 
df0 = DataFrame([P0[1]], nomes)
df0.estabilidade .= Int(P0[5])
df0.ponto .= "P0"
df0.R0s .= P0[2]
df0.R0r .= P0[3]

# Ponto P1 (Cepa Resistente)
if P1 !== nothing

    df1 = DataFrame([P1[1]], nomes)
    df1.estabilidade .= Int(P1[5])
    df1.ponto .= "P1"
    df1.R0s .= P1[2]
    df1.R0r .= P1[3]

else

    df1 = DataFrame()

end

# Ponto P2 (Coexistência)
df2 = DataFrame()

if P2 !== nothing

    for eq in P2

        df = DataFrame([eq[1]], nomes)

        df.estabilidade .= Int(eq[5])
        df.ponto .= "P2"
        df.R0s .= eq[2]
        df.R0r .= eq[3]

        append!(df2, df)

    end

end

df_total = vcat(df0, df1, df2)

df_total.beta .= beta_teste

cols = [
    :beta,
    :R0s,
    :R0r,
    :ponto,
    :estabilidade
]

select!(df_total, cols, Not(cols))

XLSX.writetable(
    "resultados_modelo.xlsx",
    df_total,
    sheetname="Resultados",
    overwrite=true
)

# =========================================================================
# ## DIAGRAMA

beta_teste = 0.005  
phi_teste  = 0.75   

P0 = calcular_P0(beta_teste)  # Equilíbrio Livre da Doença
P1 = calcular_P1(beta_teste)  # Equilíbrio de Cepa Resistente Isolada
P2 = calcular_P2(beta_teste)  # Equilíbrio de Coexistence (Numérico via NLsolve)

println("Suscetíveis no equilíbrio P1: ", P1[1][1])

if P2 != nothing
    println("Suscetíveis no equilíbrio P2: ", P2[1][1][1])
end

# 3. Verificação dos tipos de dados (Crucial para não dar erro de índice depois)
println("Tipo do retorno do P1: ", typeof(P1))
println("Tipo do retorno do P2: ", typeof(P2))