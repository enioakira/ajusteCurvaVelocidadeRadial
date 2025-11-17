using Calculus
using ForwardDiff
using LinearAlgebra
include("dados/dados.jl")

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

function newton_raphson(f, x0, tol)
	while norm(f(x0)) > tol
		df(x) = derivative(f, x)
		x0 = x0 - f(x0) / df(x0)
	end
	return x0
end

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

function qui_quadrado(t, s, err, f)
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
	omega = 2 * pi * f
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
		Xf = qui_quadrado(t, s, err, f[i])
		p[i] = (X0 - Xf) / X0
	end
	return p
end

function qui_quadrado_kep(t, s, err, vt)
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
		C = C + w[i] * cos(vt[i])
		S = S + w[i] * sin(vt[i])
		YY2 = YY2 + (w[i] * (s[i]^2))
		YC2 = YC2 + w[i] * s[i] * cos(vt[i])
		YS2 = YS2 + w[i] * s[i] * sin(vt[i])
		CC2 = CC2 + w[i] * cos(vt[i]) * cos(vt[i])
		SS2 = SS2 + w[i] * sin(vt[i]) * sin(vt[i])
		CS2 = CS2 + w[i] * cos(vt[i]) * sin(vt[i])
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

function potencia_eT0vt(t, s, err, f, e_max, resolucao, tol)
	X0 = qui_quadrado_0(s, err)
	e = range(0.01, e_max, resolucao)
	P = 1/f
	T = (maximum(t) - minimum(t))/2
	t0 = range(t[length(t)] - T, t[length(t)], resolucao)
	#t0 = range(t[1], (t[1] + (P + (P/2))), resolucao)
	#t0 = range(t[length(t)] - (P + (P/2)), t[length(t)], resolucao) #Verificar no gráfico qual o t faz o v(t) = 0
	eBest = e[1]
	t0Best = t0[1]
	vt = zeros(length(t))
	vtBest = zeros(length(t))
	pBest = 0.0
	pCurr = 0.0
	for i in 1:resolucao
		for j in 1:resolucao
			for k in 1:length(t)
				M = ((2*pi)/P) * (t[k] - t0[j]) #Palpite inicial E0 = M 
				g(E0) = E0 - e[i] * sin(E0) - M  # Função f(x)
				E = newton_raphson(g, M, tol)
				vt[k] = 2 * atan(sqrt((1+e[i])/(1-e[i])) * tan(E/2))
			end
			Xf = qui_quadrado_kep(t, s, err, vt)
			pCurr = (X0 - Xf) / X0
			if pCurr > pBest
				eBest = e[i]
				t0Best = t0[j]
				vtBest = copy(vt)
				pBest = pCurr
			end
		end
	end
	R = eBest, t0Best, pBest, vtBest
	return R
end

function potencia_new_P(t, s, err, f, best, e, t0, resolucao, tol)
	X0 = qui_quadrado_0(s, err)
	meio_res = resolucao÷2
	vt = zeros(length(t))
	newBest = 0
	pBest = 0.0
	pCurr = 0.0

	esq = 1
	dir = length(f)
	if (best - meio_res > 1)
		esq = best - meio_res
	end
	if (best + meio_res < length(f))
		dir = best + meio_res
	end

	esq = 1
	dir = length(f)

	for i in esq:dir
		P = 1/f[i]
		for j in 1:length(t)
			M = ((2*pi)/P) * (t[j] - t0)
			g(E0) = E0 - e * sin(E0) - M  # Função f(x)
			E = newton_raphson(g, M, tol)
			vt[j] = 2 * atan(sqrt((1+e)/(1-e)) * tan(E/2))
		end
		Xf = qui_quadrado_kep(t, s, err, vt)
		pCurr = (X0 - Xf) / X0
		if pCurr > pBest
			newBest = i
			pBest = pCurr
		end
	end
	return newBest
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

function anomaliaVerdadeira(t, P, e, tau, tol)
	vt = zeros(length(t))
	for i in 1:length(t)
		M = ((2*pi)/P) * (t[i] - tau) #Palpite inicial E0 = M 
		g(E0) = E0 - e * sin(E0) - M  # Função f(x)
		E = newton_raphson(g, M, tol)
		vt[i] = 2 * atan(sqrt((1+e)/(1-e)) * tan(E/2))
	end
	return vt
end


function main()
	arquivoDados = "dados/HD16175.csv"#HD4313HD6434HD101930
	println("Dados: $arquivoDados")
	t = convert(Vector{Float64}, dados.getColuna(arquivoDados, 1, 1)) #Tempos
	s = convert(Vector{Float64}, dados.getColuna(arquivoDados, 2, 1)) #Vel. radiais
	err = convert(Vector{Float64}, dados.getColuna(arquivoDados, 3, 1)) #Incertezas
	println("Tem ", length(t), " pontos.")
    f = frequencia(t, 20, 20) #Frequências
    p = potencia(t, s, err, f) #Potências
    best = indice_do_maior_valor(p, length(p))
	println("χ²_GLS = ", qui_quadrado(t, s, err, f[best]))
	e_max = 0.8 #Define o maior valor para excentricidade
    resolucao = 40 #Define a resolução do grid de e e τ
    tol = 0.001  # Tolerância de erro na função newton_raphson
    e, t0, p_kep, vt = potencia_eT0vt(t, s, err, f[best], e_max, resolucao, tol)
	newBest = potencia_new_P(t, s, err, f, best, e, t0, resolucao, tol)
	println("χ²_Kep = ", qui_quadrado_kep(t, s, err, vt))
	println("P = ", (1/f[newBest]))
	e, t0, p_kep, vt = potencia_eT0vt(t, s, err, f[newBest], e_max, resolucao, tol)
	println("e = ", e)
    println("τ = ", t0)
	a, b, c = coeficientes(t, s, err, vt)
    k = sqrt(a^2 + b^2)
	println("K = ", k)
    cosomega = a/k
	println("cos(ω) = $cosomega")
	println("ω(graus) = ", acos(cosomega) * 180/pi)
	println("γ = ", -(k*e*cosomega - c))

	vr = zeros(length(t))
	somaQuadratica = 0.0
	for i in 1:length(t)
		vr[i] = c + a * cos(vt[i]) + b * sin(vt[i])
		somaQuadratica = somaQuadratica + (s[i] - vr[i])^2
	end
	rms = sqrt((1/length(t)) * somaQuadratica)
	println("rms = $rms")
end
main()