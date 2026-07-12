import matplotlib.pyplot as plt

def parse_output(file_path):
    triangles = []
    guards = []

    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            points = []
            parts = line.split('(')
            
            for part in parts[1:]:
                coord_str = part.split(')')[0]
                x, y = map(float, coord_str.split(','))
                points.append((x, y))
    

            if len(points) == 3:
                triangles.append(points)
            elif len(points) == 1:
                guards.extend(points)
            

    return triangles, guards


def plot_triangulation(triangles, guards):
    plt.figure()

    for tri in triangles:
        x = [p[0] for p in tri] + [tri[0][0]]
        y = [p[1] for p in tri] + [tri[0][1]]
        plt.plot(x, y, color='lightblue')

    edge_count = {}

    for tri in triangles:
        edges = [
            (tri[0], tri[1]),
            (tri[1], tri[2]),
            (tri[2], tri[0])
        ]
        for a, b in edges:
            edge = tuple(sorted([a, b]))
            edge_count[edge] = edge_count.get(edge, 0) + 1


    for (a, b), cnt in edge_count.items():
        if cnt == 1:
            plt.plot([a[0], b[0]], [a[1], b[1]], color='black')

    if guards:
        gx = [g[0] for g in guards]
        gy = [g[1] for g in guards]
        plt.scatter(gx, gy, color='red', zorder=5, label='Guards') 

    plt.gca().set_aspect('equal')
    plt.title("Polygon Triangulation with Guards")
    plt.legend()
    plt.show()


triangles, guards = parse_output("output.txt")
plot_triangulation(triangles, guards)