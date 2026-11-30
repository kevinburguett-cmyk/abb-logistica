"""
Matemáticas Discretas - Unidad 5 - Equipo 3 (Escenario 2)
Red de distribución logística de última milla.

Árbol Binario de Búsqueda (ABB) de almacenes, recorridos
preorden / inorden / postorden e integración con Dijkstra.
"""
import heapq


# Datos del dominio: aristas no dirigidas {u, v} = costo (pesos)

ARISTAS = {
    ("A", "B"): 6, ("A", "C"): 3, ("B", "C"): 2, ("B", "D"): 5,
    ("C", "D"): 4, ("C", "E"): 8, ("D", "E"): 3, ("D", "F"): 7,
    ("E", "G"): 4, ("F", "G"): 2, ("F", "H"): 6, ("G", "H"): 3,
}

# Conjunto desordenado inicial que se inserta en el ABB
ORDEN_INSERCION = ["D", "B", "F", "A", "C", "E", "G", "H"]


def lista_adyacencia():
    """Construye {almacén: {vecino: costo}} a partir de ARISTAS."""
    ady = {}
    for (u, v), costo in ARISTAS.items():
        ady.setdefault(u, {})[v] = costo   # carretera de doble sentido:
        ady.setdefault(v, {})[u] = costo   # se registra en ambos sentidos
    return ady


class Nodo:
    """Nodo del ABB: guarda el almacén y su lista de adyacencia."""

    def __init__(self, clave, vecinos):
        self.clave = clave      # etiqueta del almacén (llave de orden)
        self.vecinos = vecinos  # {vecino: costo} para Dijkstra
        self.izq = None         # subárbol con claves menores
        self.der = None         # subárbol con claves mayores


class ABB:
    """Árbol binario de búsqueda ordenado alfabéticamente."""

    def __init__(self):
        self.raiz = None
        self.tamano = 0

    # inserción
    def insertar(self, clave, vecinos, verbose=False):
        """Inserta una clave; devuelve el número de comparaciones."""
        nuevo = Nodo(clave, vecinos)
        self.tamano += 1
        if self.raiz is None:
            self.raiz = nuevo
            if verbose:
                print(f"Insertar {clave}: es la raíz")
            return 0
        actual, comparaciones = self.raiz, 0
        while True:
            comparaciones += 1
            if clave < actual.clave:            # va a la izquierda
                if verbose:
                    print(f"Insertar {clave}: {clave} < {actual.clave} -> izquierda")
                if actual.izq is None:
                    actual.izq = nuevo
                    return comparaciones
                actual = actual.izq
            else:                               # va a la derecha
                if verbose:
                    print(f"Insertar {clave}: {clave} > {actual.clave} -> derecha")
                if actual.der is None:
                    actual.der = nuevo
                    return comparaciones
                actual = actual.der

    # búsqueda
    def buscar(self, clave):
        """Devuelve (nodo, comparaciones); nodo es None si no existe."""
        actual, comparaciones = self.raiz, 0
        while actual is not None:
            comparaciones += 1
            if clave == actual.clave:
                return actual, comparaciones
            actual = actual.izq if clave < actual.clave else actual.der
        return None, comparaciones

    # recorridos 
    def preorden(self, nodo, salida):
        """Raíz -> izquierdo -> derecho."""
        if nodo:
            salida.append(nodo.clave)
            self.preorden(nodo.izq, salida)
            self.preorden(nodo.der, salida)
        return salida

    def inorden(self, nodo, salida):
        """Izquierdo -> raíz -> derecho (devuelve las claves ordenadas)."""
        if nodo:
            self.inorden(nodo.izq, salida)
            salida.append(nodo.clave)
            self.inorden(nodo.der, salida)
        return salida

    def postorden(self, nodo, salida):
        """Izquierdo -> derecho -> raíz."""
        if nodo:
            self.postorden(nodo.izq, salida)
            self.postorden(nodo.der, salida)
            salida.append(nodo.clave)
        return salida

    # impresión del árbol 
    def mostrar(self, nodo=None, prefijo="", lado="", es_ultimo=True, raiz=True):
        """Dibuja el árbol en la terminal (cada hijo indica izq/der)."""
        if raiz:
            nodo = self.raiz
            print(nodo.clave)
        hijos = [(h, t) for h, t in ((nodo.izq, "izq"), (nodo.der, "der")) if h]
        for i, (hijo, tipo) in enumerate(hijos):
            ultimo = i == len(hijos) - 1
            print(f"{prefijo}{'└── ' if ultimo else '├── '}{tipo}: {hijo.clave}")
            self.mostrar(hijo, prefijo + ("    " if ultimo else "│   "),
                         tipo, ultimo, raiz=False)

    # propiedades 
    def altura(self, nodo):
        """Altura del subárbol: número de aristas del camino más largo."""
        if nodo is None:
            return -1
        return 1 + max(self.altura(nodo.izq), self.altura(nodo.der))

    def profundidad(self, clave):
        """Número de aristas desde la raíz hasta la clave (-1 si no está)."""
        actual, nivel = self.raiz, 0
        while actual is not None:
            if clave == actual.clave:
                return nivel
            actual = actual.izq if clave < actual.clave else actual.der
            nivel += 1
        return -1



# Integración ABB + Dijkstra

def dijkstra_con_abb(abb, origen, destino):
    """
    Ruta de menor costo entre dos almacenes.
    Cada vez que se fija un vértice, sus vecinos se obtienen buscando
    el nodo en el ABB (O(log n) si está balanceado). La cola de
    prioridad es un montículo binario (heapq).
    Devuelve (costo, ruta, búsquedas_en_abb, comparaciones_totales).
    """
    dist = {origen: 0}
    previo = {}
    cola = [(0, origen)]
    fijados, busquedas, comparaciones = set(), 0, 0

    while cola:
        d, u = heapq.heappop(cola)
        if u in fijados:
            continue                      # entrada obsoleta del montículo
        fijados.add(u)
        if u == destino:
            break
        nodo, comps = abb.buscar(u)       # consulta al ABB
        busquedas += 1
        comparaciones += comps
        for v, costo in nodo.vecinos.items():
            nueva = d + costo
            if nueva < dist.get(v, float("inf")):   # relajación
                dist[v] = nueva
                previo[v] = u
                heapq.heappush(cola, (nueva, v))

    ruta, v = [destino], destino
    while v != origen:
        v = previo[v]
        ruta.append(v)
    return dist[destino], ruta[::-1], busquedas, comparaciones


def construir_abb(orden):
    """Construye un ABB insertando las claves en el orden dado."""
    ady = lista_adyacencia()
    abb = ABB()
    for clave in orden:
        abb.insertar(clave, ady[clave])
    return abb


def main():
    ady = lista_adyacencia()

    print("=== 1. INSERCIÓN EN EL ABB ===")
    print("Conjunto inicial:", ORDEN_INSERCION)
    abb = ABB()
    for clave in ORDEN_INSERCION:
        abb.insertar(clave, ady[clave], verbose=True)
    print(f"Nodos: {abb.tamano} | Altura: {abb.altura(abb.raiz)}")
    print("\nEstructura del ABB (raíz arriba):")
    abb.mostrar()

    print("\n=== 2. RECORRIDOS ===")
    print("Preorden :", " ".join(abb.preorden(abb.raiz, [])))
    print("Inorden  :", " ".join(abb.inorden(abb.raiz, [])))
    print("Postorden:", " ".join(abb.postorden(abb.raiz, [])))

    print("\n=== 3. INTEGRACIÓN CON DIJKSTRA (A -> H) ===")
    costo, ruta, busquedas, comps = dijkstra_con_abb(abb, "A", "H")
    print("Ruta óptima  :", " -> ".join(ruta))
    print("Costo mínimo :", costo, "pesos")
    print(f"Consultas al ABB: {busquedas} ({comps} comparaciones)")

    print("\n=== 4. ABB BALANCEADO VS DESBALANCEADO ===")
    ordenado = construir_abb(sorted(ORDEN_INSERCION))
    for nombre, arbol in (("Balanceado   ", abb), ("Desbalanceado", ordenado)):
        _, c = arbol.buscar("H")
        print(f"{nombre}: altura = {arbol.altura(arbol.raiz)}, "
              f"comparaciones para buscar H = {c}")


if __name__ == "__main__":
    main()