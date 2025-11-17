module dados

function getDados(arquivo)
	f = open(arquivo, "r")
	linhas = readlines(f)
	close(f)
	return linhas
end

function setDados(arquivo, conteudo)
	file = open(arquivo, "w")
	write(file, conteudo)
	close(file)
end

function getColuna(arquivo, coluna, linhasCabecalho)
	f = open(arquivo, "r")
	linhas = readlines(f)
	i = 0
	d = []
	for linha in linhas
		i = i + 1
		if (i > linhasCabecalho)
			valores = split(linha)
			push!(d, tryparse(Float64, valores[coluna]))
		end
	end
	close(f)
	return d
end

function getX(arquivo)
	f = open(arquivo, "r")
	linhas = readlines(f)
	i = 0
	d = []
	tipoArquivo = split(arquivo, ".")
	if (getindex(tipoArquivo,2) == "tbl")
		for linha in linhas
			i = i + 1
			if (i > 21)
				linha = lstrip(linha)
				lim = findnext(isequal(' '), linha, 1)
				x = SubString(linha,1, lim)
				push!(d, tryparse(Float64, x))
			end
		close(f)
		end
	elseif (getindex(tipoArquivo,2) == "csv")
		for linha in linhas
			i = i + 1
			if (i > 1)
				linha = lstrip(linha)
				lim = findnext(isequal('	'), linha, 1)
				x = SubString(linha,1, lim)
				x = lstrip(x)
				x = rstrip(x)
				push!(d, tryparse(Float64, x))
			end
		close(f)
		end
	end
	return d
end

function getY(arquivo)
	f = open(arquivo, "r")
	linhas = readlines(f)
	i = 0
	vr = []
	tipoArquivo = split(arquivo, ".")
	if (getindex(tipoArquivo,2) == "tbl")
		for linha in linhas
			i = i + 1
			if (i > 21)
				linha = lstrip(linha)
				ini = findnext(isequal(' '), linha, 1)
				y = SubString(linha, ini, length(linha))
				y = lstrip(y)
				
				fin = findnext(isequal(' '), y, 1)
				y = SubString(y, 1, fin)
				y = rstrip(y)
				push!(vr, tryparse(Float64, y))
				
			end
			close(f)
		end
	elseif (getindex(tipoArquivo,2) == "csv")
		for linha in linhas
			i = i + 1
			if (i > 1)
				linha = lstrip(linha)
				ini = findnext(isequal('	'), linha, 1)
				y = SubString(linha, ini, length(linha))
				y = lstrip(y)
				fin = findnext(isequal('	'), y, 1)
				y = SubString(y, 1, fin)
				y = rstrip(y)
				push!(vr, tryparse(Float64, y))
			end
			close(f)
		end
	end
	return vr
end

function getE(arquivo)
	f = open(arquivo, "r")
	linhas = readlines(f)
	i = 0
	vr = []
	tipoArquivo = split(arquivo, ".")
	if (getindex(tipoArquivo,2) == "tbl")
		for linha in linhas
			i = i + 1
			if (i > 21)
				linha = lstrip(linha)
				ini = findnext(isequal(' '), linha, 1)
				y = SubString(linha, ini, length(linha))
				y = lstrip(y)
				
				interm = findnext(isequal(' '), y, 1)
				y = SubString(y, interm, length(y))
				y = lstrip(y)
				y = rstrip(y)
				push!(vr, tryparse(Float64, y))
				
			end
			close(f)
		end
	elseif (getindex(tipoArquivo,2) == "csv")
		for linha in linhas
			i = i + 1
			if (i > 1)
				linha = lstrip(linha)
				ini = findnext(isequal('	'), linha, 1)
				y = SubString(linha, ini, length(linha))
				y = lstrip(y)
				mid = findnext(isequal('	'), y, 1)
				y = SubString(y, mid, length(y))
				y = lstrip(y)
				push!(vr, tryparse(Float64, y))
			end
			close(f)
		end
	end
	return vr
end

end