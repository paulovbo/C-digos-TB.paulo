using Gnuplot

# 1. Filtros para P2 e P3 (iguais ao seu código)
df_check = @chain df_limpo begin
    @filter(beta == 4.0)
    @mutate(Estabilidade = ifelse(Estabilidade .== "true", "Estável", "Instável"))
end

df_p0 = @filter(df_check, Ponto == "P0")
df_p1 = @filter(df_check, Ponto == "P1")
df_p2 = @filter(df_check, Ponto == "P2")

# Paletas de cores (na mesma ordem alfabética usada pelo scale_color_manual)
cores_p1 = [
    "#7F3C8D", "#11A579", "#3969AC", "#F2B701",
    "#E73F74", "#80BA5A", "#E68310", "#008695",
    "#CF1C90", "#f97b72", "#4b4b8f", "#A5AA99"
]
niveis_p1 = sort(unique(df_resumo.Lista_Pontos))

cores_est = ["#7F3C8D", "#11A579"]
niveis_est = sort(unique(df_check.Estabilidade))
mapa_est = Dict(n => cores_est[mod1(i, length(cores_est))] for (i, n) in enumerate(niveis_est))

# Formas no Gnuplot: 7 = círculo cheio, 9 = triângulo para cima, 13 = losango cheio
camadas = [
    (df_p0, 7),
    (df_p1, 9),
    (df_p2, 13)
]


# ==========================================================
# GRÁFICO 1 (Topo — largura total)
# ==========================================================
cmds1 = Any["""
    set origin 0.0, 0.5
    set size 1.0, 0.5
    set border 3 lc rgb 'black' lw 1.2
    set tics nomirror out font ',16'
    unset grid
    set xlabel 'β' font ',30'
    set ylabel 'φ' font ',30'
    set key outside right center nobox noenhanced font ',16'
"""]

for (i, nivel) in enumerate(niveis_p1)
    sub = filter(:Lista_Pontos => isequal(nivel), df_resumo)
    if !isempty(sub)
        cor = cores_p1[mod1(i, length(cores_p1))]
        push!(cmds1, sub.beta, sub.phi, "with points pt 7 ps 1.5 lc rgb '$cor' title '$nivel'")
    end
end

push!(cmds1, "set arrow 1 from 4.0, graph 0 to 4.0, graph 1 nohead front lc rgb 'black' dt 2 lw 4")

# ==========================================================
# GRÁFICO 2 (Base esquerda — 1/3 da largura, sem legenda)
# ==========================================================
cmds2 = Any["""
    set origin 0.0, 0.0
    set size 0.4, 0.5
    set border 3 lc rgb 'black' lw 1.2
    set tics nomirror out font ',16'
    unset grid
    unset arrow 1
    unset key
    set xlabel 'φ' font ',30'
    set ylabel 'I_r' font ',30'
"""]

for (df, pt) in camadas, nivel in niveis_est
    sub = filter(:Estabilidade => isequal(nivel), df)
    if !isempty(sub)
        cor = mapa_est[nivel]
        push!(cmds2, sub.phi, sub.Ir, "with points pt $pt ps 1.5 lc rgb '$cor' notitle")
    end
end



# Limites reais de p3 com 5% de margem (dispensa o uso de noautoscale)
xs = filter(isfinite, collect(skipmissing(df_check.phi)))
ys = filter(isfinite, collect(skipmissing(df_check.Is)))
xmin, xmax = extrema(xs)
ymin, ymax = extrema(ys)
dx = xmax == xmin ? 1.0 : 0.05 * (xmax - xmin)
dy = ymax == ymin ? 1.0 : 0.05 * (ymax - ymin)
x_fora = xmin - 10 * dx
y_fora = ymin - 10 * dy


mapa_formas = [("P0", 7), ("P1", 9), ("P2", 13)]
mapa_est    = [("Instável","#7F3C8D"), ("Estável", "#11A579")]

# ==========================================================
# GRÁFICO 3 (Base direita — forma por Ponto, cor por Estabilidade)
# ==========================================================
cmds3 = Any["""
    set origin 0.4, 0.0
    set size 0.6, 0.5
    set border 3 lc rgb 'black' lw 1.2
    set tics nomirror out font ',16'
    unset grid
    set xrange [$(xmin - dx):$(xmax + dx)]
    set yrange [$(ymin - dy):$(ymax + dy)]
    set key outside right center nobox noenhanced spacing 1.3 font ',16'
    set xlabel 'φ' font ',30'
    set ylabel 'I_s' font ',30'
"""]

# 1. Dados reais (sem título para não duplicar entradas)
for (ponto, pt) in mapa_formas, (nivel, cor) in mapa_est
    sub = filter(r -> isequal(r.Ponto, ponto) && isequal(r.Estabilidade, nivel), df_check)
    if !isempty(sub)
        push!(cmds3, sub.phi, sub.Is, "with points pt $pt ps 1.5 lc rgb '$cor' notitle")
    end
end

# 2. Legenda das formas (P0, P1, P2 em preto)
for (ponto, pt) in mapa_formas
    push!(cmds3, [x_fora], [y_fora], "with points pt $pt ps 1.5 lc rgb 'black' title '$ponto'")
end

# 3. Legenda das cores (Estabilidade como traço colorido, sem criar uma 4ª forma)
for (nivel, cor) in mapa_est
    push!(cmds3, [x_fora, x_fora - dx], [y_fora, y_fora], "with lines lw 5 lc rgb '$cor' title '$nivel'")
end

# Monta cada subplot em sua própria chamada e exibe no final
@gp "set multiplot" :-
@gp :- 1 cmds1... :-
@gp :- 2 cmds2... :-
@gp :- 3 cmds3...

Gnuplot.save("grafico.png", term="pngcairo size 1200,800")
Gnuplot.savescript("script.gp")