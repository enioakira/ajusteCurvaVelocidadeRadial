using Plots
include("dados/dados.jl")

function frequencia(t, f_por_pico, nyquist)
	T = maximum(t) - minimum(t)
	delta_f = inv(f_por_pico * T)
	f_min = delta_f/2.0
	f_max = (nyquist * length(t)) / (2 * T)
	f = []
	f_curr = f_min
	while (f_curr <= f_max)
		push!(f, f_curr)
		f_curr = f_curr + delta_f
	end
	return f
end

function qui_quadrado_0(s, err)
	W = 0.0
	Y = 0.0
	YY2 = 0.0
	w = zeros(length(err))

	for i in 1:length(s)
		W = W + (1/(err[i]^2))
	end
	for i in 1:length(s)
		w[i] = (1/W) * (1/(err[i]^2))
		Y = Y + (w[i] * s[i])
		YY2 = YY2 + (w[i] * (s[i]^2))
	end
	YY = YY2 - (Y * Y)
	return W * YY
end

function qui_quadrado(t, s, err, omega)
	W = 0.0
	Y = 0.0
	C = 0.0
	S = 0.0
	YY2 = 0.0
	YC2 = 0.0
	YS2 = 0.0
	CC2 = 0.0
	SS2 = 0.0
	CS2 = 0.0
	w = zeros(length(t))
	for i in 1:length(t)
		W = W + (1/(err[i]^2))
	end
	for i in 1:length(t)
		w[i] = (1/W) * (1/(err[i]^2))
		Y = Y + w[i] * s[i]
		C = C + w[i] * cos(omega * t[i])
		S = S + w[i] * sin(omega * t[i])
		YY2 = YY2 + (w[i] * (s[i]^2))
		YC2 = YC2 + w[i] * s[i] * cos(omega * t[i])
		YS2 = YS2 + w[i] * s[i] * sin(omega * t[i])
		CC2 = CC2 + w[i] * cos(omega * t[i]) * cos(omega * t[i])
		SS2 = SS2 + w[i] * sin(omega * t[i]) * sin(omega * t[i])
		CS2 = CS2 + w[i] * cos(omega * t[i]) * sin(omega * t[i])
	end
	YY = YY2 - Y * Y
	YC = YC2 - Y * C
	YS = YS2 - Y * S
	CC = CC2 - C * C
	SS = SS2 - S * S
	CS = CS2 - C * S
	D = CC * SS - CS * CS
	quiQuadrado = YY - ((SS * YC^2) / D) - ((CC * YS^2) / D) + (2 * (CS * YC * YS) / D)
	return quiQuadrado * W
end

function potencia(t, s, err, f)
	p = zeros(length(f))
	X0 = qui_quadrado_0(s, err)
	for i in 1:length(f)
		Xf = qui_quadrado(t, s, err, (2*pi*f[i]))
		p[i] = (X0 - Xf) / X0
	end
	return p
end

function coeficientes(t, s, err, vt)
	W = 0.0
	Y = 0.0
	C = 0.0
	S = 0.0
	YC2 = 0.0
	YS2 = 0.0
	CC2 = 0.0
	SS2 = 0.0
	CS2 = 0.0
	w = zeros(length(t))
	for i in 1:length(t)
		W = W + (1/(err[i]^2))
	end
	for i in 1:length(t)
		w[i] = (1/W) * (1/(err[i]^2))
		Y = Y + w[i] * s[i]
		C = C + w[i] * cos(vt[i])
		S = S + w[i] * sin(vt[i])
		YC2 = YC2 + w[i] * s[i] * cos(vt[i])
		YS2 = YS2 + w[i] * s[i] * sin(vt[i])
		CC2 = CC2 + w[i] * cos(vt[i]) * cos(vt[i])
		SS2 = SS2 + w[i] * sin(vt[i]) * sin(vt[i])
		CS2 = CS2 + w[i] * cos(vt[i]) * sin(vt[i])
	end
	YC = YC2 - Y * C
	YS = YS2 - Y * S
	CC = CC2 - C * C
	SS = SS2 - S * S
	CS = CS2 - C * S
	D = CC * SS - CS * CS
	a = (YC * SS - YS * CS) / D
	b = (YS * CC - YC * CS) / D
	c = Y - a * C - b * S
	R = vcat(a, b, c)
	return R
end

function indice_do_maior_valor(vet, n)
	if n == 1
		return 1
	end
	k = indice_do_maior_valor(vet, n - 1)
	if vet[n] > vet[k]
		return n
	else
		return k
	end
end

function main()
	arquivoDados = "dados/HD16175.csv"#dados/HD6434dados/HD10647HD101930
	println("Dados: $arquivoDados")
	
	#Periodograma Lomb-Scargle
	t = convert(Vector{Float64}, dados.getColuna(arquivoDados, 1, 1)) #Tempos
	y = convert(Vector{Float64}, dados.getColuna(arquivoDados, 2, 1)) #Vel. radiais
	err = convert(Vector{Float64}, dados.getColuna(arquivoDados, 3, 1)) #Incertezas
	println("Tem N = ", length(t), " pontos.")
	f = frequencia(t, 20, 20) #Frequências
    p = potencia(t, y, err, f) #Potências

	#----------gráfico potencia x frequencia---------------
	#plot(f, p, lab="p(ν)", linewidth=4)
	#xlabel!("Frequência")
	#savefig(ylabel!("Potência"), "potenciaFrequencia.png")
	#----------gráfico potencia x frequencia---------------

	best = indice_do_maior_valor(p, length(p)) #Maior p
    n = 2 * pi * f[best]

    a1, b1, c1 = coeficientes(t, y, err, (n .* t))
	println("a1 = ", a1, "	b1 = ", b1, "	c1 = ", c1)
    
	s1 = zeros(length(t))
	for i in 1:length(s1)
		s1[i] = a1 * cos(n*t[i]) + b1 * sin(n*t[i]) + c1
	end

	#----------gráfico ajuste---------------
	#scatter(t, s1, lab="y")
	#plot(f, p, lab="p(ν)", linewidth=4)
	#xlabel!("tempo (DJ)")
	#ylabel!("velocidade radial (m/s)")
	#savefig(plot!(t_fit, s_fit, lab="pericentro", linewidth=4), "ajustePeriodo.png")
	#----------gráfico potencia x frequencia---------------

	residuos = zeros(length(t))
	for i in 1:length(residuos)
		residuos[i] = y[i] - s1[i]
	end

	a2, b2, c2 = coeficientes(t, residuos, err, (2*n .* t))
	println("a2=",a2," b2=",b2, " c2=$c2")
	println("-----estimativas-----")
    println("P = ", (1/f[best]))
    k = sqrt(a1^2 + b1^2)
	println("K = $k")
	println("γ = $c1")
	e = sqrt((a2^2 + b2^2)/k^2)
	println("e = $e")
	alfa = atan((-b1), a1)
	println("alfa = $alfa")
	beta = atan((-b2), a2)
	println("beta = $beta")
	tau = (alfa - beta)/n
	println("τ = ", tau)
	println("t[1]+τ = ", t[1]+tau)
	omega = 2*alfa - beta
	println("ω = $omega")
	println("ω(graus) = ", (omega*180/pi))

	vr = zeros(length(t))
	somaQuadratica = 0.0
	for i in 1:length(t)
		vr[i] = c1 + a1 * cos(n*t[i]) + b1 * sin(n*t[i]) + a2 * cos(2*n*t[i]) + b2 * sin(2*n*t[i])
		somaQuadratica = somaQuadratica + (y[i] - vr[i])^2
	end
	rms = sqrt((1/length(t)) * somaQuadratica)
	println("rms = $rms")
end
main()