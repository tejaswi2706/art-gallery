#include <iostream>
#include <vector>
#include <algorithm>
#include <set>
#include <map>
#include <stack>
#include <cmath>
#include <array>
#include <queue>
#include <numeric>

using namespace std;

static const double EPS = 1e-10;

struct Point {
    double x, y;
    int id;
    bool operator<(const Point& a) const {
        if (fabs(y - a.y) > EPS){
            return y > a.y;
        }else{
            return x < a.x;
        }
    }
};

double ccw(Point a, Point b, Point c) {
    return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
}

struct Polygon {
    vector<Point> V;
    vector<int> next, prev;
    int n;
};

enum VType { START, END, SPLIT, MERGE, REG_L, REG_R };

struct SweepEdge {
    int id;
    Polygon* poly;
    mutable double* sweepY;

    //computing x coord of intersection with sweep line
    double getX(const Point& A, const Point& B) const {
        if (fabs(B.y - A.y) > EPS) {
            return A.x + (B.x - A.x) * (*sweepY - A.y) / (B.y - A.y);
        }else{
            return min(A.x, B.x);
        }
    }

    bool operator<(const SweepEdge& other) const {
        if (id == other.id) return false;

        Point A1 = poly->V[id];
        Point B1 = poly->V[poly->next[id]];

        Point A2 = other.poly->V[other.id];
        Point B2 = other.poly->V[other.poly->next[other.id]];

        double x1 = getX(A1, B1);
        double x2 = other.getX(A2, B2);

        if (fabs(x1 - x2) > EPS)
            return x1 < x2;

        return id < other.id;
    }
};

struct Decomposer {
    Polygon* P;
    double sweepY;
    vector<VType> types;
    set<SweepEdge> status;
    map<int, int> helper;
    set<pair<int, int>> diagonals;

    Decomposer(Polygon* p) : P(p) {}

    void add_diag(int u, int v) {
        if (u == v || P->next[u] == v || P->prev[u] == v){
            return;
        }
        diagonals.insert({min(u, v), max(u, v)});
    }

    void run() {
        int n = P->n; 
        types.resize(n);

        for (int i = 0; i < n; i++) {
            types[i] = START;
        }

        vector<int> q(n);

        for (int i = 0; i < n; i++) {
            q[i] = i;
            Point v = P->V[i]; 
            Point prev = P->V[P->prev[i]];
            Point next = P->V[P->next[i]];
            bool prev_above = ((prev.y > v.y) || (prev.y == v.y && prev.x < v.x));
            bool next_above = ((next.y > v.y) || (next.y == v.y && next.x < v.x));
            double turn = ccw(prev, v, next);
        
            if (prev_above && next_above){
                types[i] = (turn < -EPS) ? MERGE : END;
            }else if (!prev_above && !next_above){
                types[i] = (turn < -EPS) ? SPLIT : START;
            }else{
                types[i] = prev_above ? REG_L : REG_R;
            }
        }

        sort(q.begin(), q.end(), [&](int a, int b) { return P->V[a] < P->V[b]; });

        for (int i : q) {
            
            sweepY = P->V[i].y; 
            VType t = types[i];
            if (t==START){ 
                status.insert({i, P, &sweepY}); 
                helper[i] = i; 
            }else if (t==END) {
                int e = P->prev[i];
                if (types[helper[e]] == MERGE){
                    add_diag(i, helper[e]);
                }
                status.erase({e, P, &sweepY});
            } else if (t==SPLIT) {
                auto it = status.lower_bound({i, P, &sweepY});
                if (it != status.begin()){
                    --it;
                    int left_edge = it->id;
                    add_diag(i, helper[left_edge]); 
                    helper[left_edge] = i;
                }
                status.insert({i, P, &sweepY}); 
                helper[i] = i;
            } else if (t==MERGE) {

                int e = P->prev[i];
                if(types[helper[e]] == MERGE){
                    add_diag(i, helper[e]);
                }
                status.erase({e, P, &sweepY});
                auto it = status.lower_bound({i, P, &sweepY});//gives edge just right of vertex
                if (it != status.begin()){ 
                    --it;
                    int left_edge = it->id;
                    if (types[helper[left_edge]] == MERGE){
                        add_diag(i, helper[left_edge]); 
                    }
                    helper[left_edge] = i; 
                }

            } else if (t==REG_L) {
                int e = P->prev[i]; 
                if (types[helper[e]] == MERGE){
                    add_diag(i, helper[e]);
                }
                status.erase({e, P, &sweepY}); 
                status.insert({i, P, &sweepY}); 
                helper[i] = i;
            } else {
                auto it = status.lower_bound({i, P, &sweepY});
                if (it != status.begin()){ 
                    --it;
                    int left_edge = it->id; 
                    if(types[helper[left_edge]] == MERGE){
                        add_diag(i, helper[left_edge]);
                    }
                    helper[left_edge] = i; 
                }
            }
        }
    }
};

struct PlanarGraph {
    int n;
    vector<vector<int>> adj;
    Polygon* poly;
    set<pair<int, int>> diagonals;

    PlanarGraph(Polygon* p, const set<pair<int, int>>& dg) : n(p->n), adj(p->n), poly(p) {
        set<pair<int, int>> edges;

        for (int i = 0; i < n; i++) {
            edges.insert({min(i, poly->next[i]), max(i, poly->next[i])});
        }

        for (auto& d : dg) {
            edges.insert({min(d.first, d.second), max(d.first, d.second)});
            diagonals.insert(d);
        }

        for (auto& e : edges) {
            adj[e.first].push_back(e.second);
            adj[e.second].push_back(e.first);
        }

        for (int i = 0; i < n; i++) {
            auto& neighbors = adj[i];
            sort(neighbors.begin(), neighbors.end(), [&](int a, int b) {
                double angleA = atan2(poly->V[a].y - poly->V[i].y, poly->V[a].x - poly->V[i].x);
                double angleB = atan2(poly->V[b].y - poly->V[i].y, poly->V[b].x - poly->V[i].x);
                if (fabs(angleA - angleB) > EPS) return angleA < angleB;

                double distA = hypot(poly->V[a].y - poly->V[i].y, poly->V[a].x - poly->V[i].x);
                double distB = hypot(poly->V[b].y - poly->V[i].y, poly->V[b].x - poly->V[i].x);
                return distA < distB;
            });
        }
    }

    vector<vector<int>> get_faces(int nv_outer) {
        vector<vector<int>> faces;
        set<pair<int, int>> seenEdges;

        for (int u = 0; u < n; ++u) {
            for (int v : adj[u]) {
                if (seenEdges.count({u, v})) continue;

                vector<int> face;
                int current = u;
                int next = v;

                while (!seenEdges.count({current, next})) {
                    seenEdges.insert({current, next});
                    face.push_back(current);

                    auto& neighbors = adj[next];
                    auto it = find(neighbors.begin(), neighbors.end(), current);
                    int idx = (distance(neighbors.begin(), it) - 1 + neighbors.size()) % neighbors.size();
                    int neighbor = neighbors[idx];

                    current = next;
                    next = neighbor;
                }

                double area = 0;
                int m = face.size();
                for (int i = 0; i < m; i++) {
                    Point p1 = poly->V[face[i]];
                    Point p2 = poly->V[face[(i + 1) % m]];
                    area += p1.x * p2.y - p2.x * p1.y;
                }

                if (area > EPS) faces.push_back(face);
            }
        }

        vector<bool> valid(faces.size(), false);
        queue<int> q;
        map<pair<int, int>, vector<int>> edgeToFaces;

        for (int i = 0; i < faces.size(); i++) {
            bool is_outer = false;
            int m = faces[i].size();

            for (int j = 0; j < m; j++) {
                int u = faces[i][j];
                int v = faces[i][(j + 1) % m];
                pair<int, int> edge = {min(u, v), max(u, v)};

                edgeToFaces[edge].push_back(i);

                if (u < nv_outer && v < nv_outer && (v == (u + 1) % nv_outer || u == (v + 1) % nv_outer)) {
                    is_outer = true;
                }
            }

            if (is_outer) {
                valid[i] = true;
                q.push(i);
            }
        }

        while (!q.empty()) {
            int currentFace = q.front();
            q.pop();

            for (int j = 0; j < faces[currentFace].size(); j++) {
                int u = faces[currentFace][j];
                int v = faces[currentFace][(j + 1) % faces[currentFace].size()];
                pair<int, int> edge = {min(u, v), max(u, v)};

                if (diagonals.count(edge)) {
                    for (int neighborFace : edgeToFaces[edge]) {
                        if (!valid[neighborFace]) {
                            valid[neighborFace] = true;
                            q.push(neighborFace);
                        }
                    }
                }
            }
        }

        vector<vector<int>> result;
        for (int i = 0; i < faces.size(); i++) {
            if (valid[i]) result.push_back(faces[i]);
        }

        return result;
    }
};

void triangulate(const vector<int>& raw, Polygon& P, const vector<Point>& orig_V, vector<array<int, 3>>& tris) {
    vector<int> f;
    for (int v : raw) {
        if (f.empty() || f.back() != v) f.push_back(v);
    }
    //removing duplicate
    if (f.size() > 1 && f.front() == f.back()){
        f.pop_back();
    }
    if (f.size() < 3) return;

    
    vector<int> sortedVerts = f;
    sort(sortedVerts.begin(), sortedVerts.end(), [&](int a, int b) { return P.V[a] < P.V[b]; });

    auto addTriangle = [&](int a, int b, int c) {
        if (a != b && b != c && a != c && fabs(ccw(orig_V[a], orig_V[b], orig_V[c])) > EPS) {
            tris.push_back({a, b, c});
        }
    };

    map<int, int> chain;
    int top = sortedVerts.front();
    int bottom = sortedVerts.back();
    int top_index = 0;
    while (f[top_index] != top){
        top_index++;
    }

    //left chain
    for (int i = 1; i < f.size(); i++) {
        int v = f[(top_index + i) % f.size()];
        if (v == bottom) break;
        chain[v] = 0;
    }

    //right chain
    for (int i = 1; i < f.size(); i++) {
        int v = f[(top_index - i + f.size()) % f.size()];
        if (v == bottom) break;
        chain[v] = 1;
    }

    stack<int> st;
    st.push(sortedVerts[0]);
    st.push(sortedVerts[1]);

    for (int i = 2; i < sortedVerts.size() - 1; i++) {
        int u = sortedVerts[i];

        //diff chains
        if (chain[u] != chain[st.top()]) {
            while (st.size() > 1) {
                int t = st.top(); st.pop();
                addTriangle(u, t, st.top());
            }
            st.pop();
            st.push(sortedVerts[i - 1]);
            st.push(u);
        } else {
            //same chain
            int last = st.top(); st.pop();
            while (!st.empty()) {
                double cp = ccw(P.V[st.top()], P.V[last], P.V[u]);
                if ((chain[u] == 0 && cp > EPS) || (chain[u] == 1 && cp < -EPS)) {
                    addTriangle(u, last, st.top());
                    last = st.top(); st.pop();
                } else break;
            }
            st.push(last);
            st.push(u);
        }
    }

    while (st.size() > 1) {
        int t = st.top(); 
        st.pop();
        addTriangle(bottom, t, st.top());
    }
}

struct DSU {
    vector<int> p;
    DSU(int n) { p.resize(n); iota(p.begin(), p.end(), 0); }
    int find(int i) { 
        return p[i] == i ? i : p[i] = find(p[i]); 
    }
    bool join(int i, int j) {
        i = find(i); j = find(j);
        if (i == j) return false;
        p[i] = j; return true;
    }
};


vector<int> place_guards_strict(const vector<array<int, 3>>& tris, int total_vertices) {
    int num_tris = tris.size();
    if (num_tris == 0) return {};

    //egdes triangles map
    map<pair<int, int>, vector<int>> edg_to_tris;
    for (int i = 0; i < num_tris; i++) {
        for (int j = 0; j < 3; j++) {
            int u = tris[i][j], v = tris[i][(j+1)%3];
            edg_to_tris[{min(u, v), max(u, v)}].push_back(i);
        }
    }

    //making spanning tree of dual graph of triangulation
    DSU dsu(num_tris);
    vector<vector<int>> dual_adj(num_tris);
    for (auto const& [e, t_idx] : edg_to_tris) {
        if (t_idx.size() == 2 && dsu.join(t_idx[0], t_idx[1])) {
            dual_adj[t_idx[0]].push_back(t_idx[1]);
            dual_adj[t_idx[1]].push_back(t_idx[0]);
        }
    }

    vector<array<int, 3>> tri_color(num_tris, {-1, -1, -1});
    vector<bool> t_vis(num_tris, false);

    for (int i = 0; i < num_tris; i++) {
        if (!t_vis[i]) {
            t_vis[i] = true;
            tri_color[i] = {0, 1, 2};
            queue<int> Q;
            Q.push(i);

            while (!Q.empty()) {
                int curr = Q.front();
                Q.pop();

                for (int nbr : dual_adj[curr]) {
                    if (!t_vis[nbr]) {
                        t_vis[nbr] = true;
                        
                        int used_mask = 0;
                        int uncolored_idx = -1;

                        //match shared vertices colors
                        for (int k = 0; k < 3; k++) {
                            int v = tris[nbr][k];
                            bool found = false;
                            for (int c = 0; c < 3; c++) {
                                if (tris[curr][c] == v) {
                                    tri_color[nbr][k] = tri_color[curr][c];
                                    used_mask |= (1 << tri_color[curr][c]);
                                    found = true;
                                    break;
                                }
                            }
                            if (!found) uncolored_idx = k;
                        }

                        //give the remaining color to new vertex
                        if (uncolored_idx != -1) {
                            for (int c = 0; c < 3; c++) {
                                if (!(used_mask & (1 << c))) {
                                    tri_color[nbr][uncolored_idx] = c;
                                    break;
                                }
                            }
                        }
                        Q.push(nbr);
                    }
                }
            }
        }
    }

    set<int> color_sets[3];
    for (int i = 0; i < num_tris; i++) {
        for (int j = 0; j < 3; j++) {
            if (tri_color[i][j] != -1) {
                color_sets[tri_color[i][j]].insert(tris[i][j]);
            }
        }
    }

    int best = 0;
    if (color_sets[1].size() < color_sets[best].size()) best = 1;
    if (color_sets[2].size() < color_sets[best].size()) best = 2;

    return vector<int>(color_sets[best].begin(), color_sets[best].end());
}

int main() {
    int T; 
    
    if (!(cin >> T)){
        return 0;
    }

    while (T--) {
        int nv; 
        cin >> nv; 
        vector<Point> pts(nv);
        for(int i = 0; i < nv; i++){ 
            cin >> pts[i].x >> pts[i].y; 
            pts[i].id = i; 
        }
        double area = 0; 
        for(int i = 0; i < nv; i++){
            area += pts[i].x * pts[(i+1)%nv].y - pts[(i+1)%nv].x * pts[i].y;
        }
        if(area < 0){
            reverse(pts.begin(), pts.end());
        }
        Polygon P; 
        P.V = pts; 
        P.n = nv; 
        P.next.resize(nv); 
        P.prev.resize(nv);
        for(int i=0; i<nv; i++){ 
            P.next[i]=(i+1)%nv; 
            P.prev[i]=(i-1+nv)%nv; 
        }
        int H; 
        cin >> H;
        for (int i = 0; i < H; i++) {
            int hv; 
            cin >> hv; 
            int start = P.V.size();
            vector<Point> hp(hv);
            for(int j = 0; j < hv; j++){
                cin >> hp[j].x >> hp[j].y; 
                hp[j].id = start + j; 
            }
            double hole_area = 0; 
            for(int j = 0; j < hv; j++){
                hole_area += hp[j].x * hp[(j+1)%hv].y - hp[(j+1)%hv].x * hp[j].y;
            }
            if(hole_area > 0){
                reverse(hp.begin(), hp.end());
            }
            for(auto& p : hp) P.V.push_back(p);
            P.next.resize(P.V.size()); 
            P.prev.resize(P.V.size());
            for(int j = 0; j < hv; j++){ 
                P.next[start+j] = start+(j+1)%hv;
                P.prev[start+j] = start+(j-1+hv)%hv; 
            }
        }

        vector<Point> original_V = P.V;
        double angle = 0.00101; 
        double ct = cos(angle), st = sin(angle);

        for(auto& p : P.V){ 
            double nx = p.x*ct - p.y*st; 
            double ny = p.x*st + p.y*ct; 
            p.x = nx; 
            p.y = ny; 
        }
        P.n = P.V.size(); 
        Decomposer md(&P); 
        md.run();
        PlanarGraph pg(&P, md.diagonals); 
        vector<vector<int>> faces = pg.get_faces(nv);
        vector<array<int, 3>> triangles; 

        for (auto& f : faces) triangulate(f, P, original_V, triangles);

        for (auto& t : triangles) cout << "(" << original_V[t[0]].x << "," << original_V[t[0]].y << ") (" << original_V[t[1]].x << "," << original_V[t[1]].y << ") (" << original_V[t[2]].x << "," << original_V[t[2]].y << ")\n";
        vector<int> guards = place_guards_strict(triangles, P.n);

        cout  << guards.size() << "\n";
        for (int g : guards) cout << "(" << original_V[g].x << "," << original_V[g].y << ")\n";
    }
    return 0;
}