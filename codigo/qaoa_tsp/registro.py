# Registro de componentes por nome. É o que liga as chaves do dicionário de
# configuração ('initialize', 'mixer', 'hamiltonian') à função que monta cada peça.
# Uma variação nova (mixer em anel, Grover, warm-start...) é só uma função registrada.


class Registro:
    def __init__(self, tipo):
        self.tipo = tipo
        self._itens = {}

    def registrar(self, nome):
        # uso: @MIXERS.registrar("XY")
        def decorador(funcao):
            self._itens[nome] = funcao
            return funcao
        return decorador

    def __getitem__(self, nome):
        if nome not in self._itens:
            raise KeyError(f"{self.tipo} '{nome}' não existe. Opções: {self.nomes()}")
        return self._itens[nome]

    def __contains__(self, nome):
        return nome in self._itens

    def nomes(self):
        return sorted(self._itens)
