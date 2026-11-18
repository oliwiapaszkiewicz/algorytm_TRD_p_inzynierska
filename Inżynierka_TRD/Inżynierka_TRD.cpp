// Algorytm TRD (Target-Reaction Decomposition) do wyznaczania minimalnych zbiorów
// prekursorów w sieciach metabolicznych wczytywanych z plików .pnt (sieci Petriego).
// Źródło: Acuña, Milreu i in., Bioinformatics 28(19), 2012, 2474-2483.
//
// Użycie:  program plik.pnt cel1 [cel2 ...]
//          cel = id miejsca (np. p12) albo jego nazwa z pliku (np. Place12).
//          Bez celu program zapyta o niego. Pomoc: program --help
//
// Podział pliku:
//   CZĘŚĆ 1: loader kolegi (bez zmian logiki)
//   CZĘŚĆ 2: algorithm TRD, przygotowanie sieci, operacje na zbiorach
//   CZĘŚĆ 3: łącznik z loaderem (buildNetwork) i main

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <set>
#include <map>
#include <algorithm>
#include <cctype>
#include <iterator>
#include <random>
#include <stdexcept>

using namespace std;

// ===========================================================================
// CZĘŚĆ 1: LOADER SIECI (kod kolegi, logika bez zmian)
// ===========================================================================

struct Reaction {
    std::string rid;
    std::string name;
    std::set<std::string> substrates;
    std::set<std::string> products;
    std::map<std::string, int> sub_weights;
    std::map<std::string, int> prod_weights;
};

class MetabolicNetworkData {
public:
    std::map<std::string, std::string> places;
    std::map<std::string, std::string> name_to_pid;
    std::map<std::string, Reaction> reactions;

    std::set<std::string> sources;
    std::set<std::string> source_transitions;
    std::map<std::string, std::vector<std::string>> producers_of;
    std::map<std::string, std::vector<std::string>> consumers_of;

    static std::string trim(const std::string& str) {
        size_t first = str.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return "";
        size_t last = str.find_last_not_of(" \t\r\n");
        return str.substr(first, (last - first + 1));
    }

    static bool is_digits(const std::string& s) {
        if (s.empty()) return false;
        for (size_t i = 0; i < s.size(); ++i) {
            if (!std::isdigit(static_cast<unsigned char>(s[i]))) return false;
        }
        return true;
    }

    void add_place(const std::string& pid, const std::string& name = "") {
        std::string clean_name = trim(name.empty() ? pid : name);
        places[pid] = clean_name;
        name_to_pid[clean_name] = pid;
        if (producers_of.find(pid) == producers_of.end()) {
            producers_of[pid] = std::vector<std::string>();
        }
        if (consumers_of.find(pid) == consumers_of.end()) {
            consumers_of[pid] = std::vector<std::string>();
        }
    }

    void add_reaction(const std::string& rid,
        const std::set<std::string>& subs,
        const std::set<std::string>& prods,
        const std::string& name = "",
        const std::map<std::string, int>& sub_w = std::map<std::string, int>(),
        const std::map<std::string, int>& prod_w = std::map<std::string, int>()) {
        for (std::set<std::string>::const_iterator it = subs.begin(); it != subs.end(); ++it) {
            if (places.find(*it) == places.end()) add_place(*it);
        }
        for (std::set<std::string>::const_iterator it = prods.begin(); it != prods.end(); ++it) {
            if (places.find(*it) == places.end()) add_place(*it);
        }

        Reaction r;
        r.rid = rid;
        r.name = trim(name.empty() ? rid : name);
        r.substrates = subs;
        r.products = prods;

        for (std::set<std::string>::const_iterator it = subs.begin(); it != subs.end(); ++it) {
            std::map<std::string, int>::const_iterator w_it = sub_w.find(*it);
            r.sub_weights[*it] = (w_it != sub_w.end()) ? w_it->second : 1;
        }
        for (std::set<std::string>::const_iterator it = prods.begin(); it != prods.end(); ++it) {
            std::map<std::string, int>::const_iterator w_it = prod_w.find(*it);
            r.prod_weights[*it] = (w_it != prod_w.end()) ? w_it->second : 1;
        }

        reactions[rid] = r;
    }

    void build_indices() {
        producers_of.clear();
        consumers_of.clear();
        source_transitions.clear();
        sources.clear();

        for (std::map<std::string, std::string>::const_iterator it = places.begin(); it != places.end(); ++it) {
            producers_of[it->first] = std::vector<std::string>();
            consumers_of[it->first] = std::vector<std::string>();
        }

        std::set<std::string> produced_by_regular;
        std::set<std::string> produced_by_source_trans;

        for (std::map<std::string, Reaction>::const_iterator it = reactions.begin(); it != reactions.end(); ++it) {
            const std::string& rid = it->first;
            const Reaction& r = it->second;

            for (std::set<std::string>::const_iterator s_it = r.substrates.begin(); s_it != r.substrates.end(); ++s_it) {
                consumers_of[*s_it].push_back(rid);
            }
            for (std::set<std::string>::const_iterator p_it = r.products.begin(); p_it != r.products.end(); ++p_it) {
                producers_of[*p_it].push_back(rid);
            }

            if (r.substrates.empty()) {
                source_transitions.insert(rid);
                produced_by_source_trans.insert(r.products.begin(), r.products.end());
            }
            else {
                produced_by_regular.insert(r.products.begin(), r.products.end());
            }
        }

        for (std::map<std::string, std::string>::const_iterator it = places.begin(); it != places.end(); ++it) {
            if (produced_by_regular.find(it->first) == produced_by_regular.end()) {
                sources.insert(it->first);
            }
        }
        sources.insert(produced_by_source_trans.begin(), produced_by_source_trans.end());
    }
};


// `context` (np. "miejsce p3") trafia tylko do ostrzezen wypisywanych na cerr, gdy
// token jest niepoprawny. Niepoprawny token jest pomijany (zmienia to topologie
// sieci), a niepoprawna waga zastepowana jest wartoscia 1 (wagi nie wplywaja na TRD).
std::vector<std::pair<std::string, int>> parse_pnt_tokens(const std::string& text_part,
    const std::string& context = "") {
    std::istringstream iss(text_part);
    std::vector<std::string> raw_tokens;
    std::string tok;
    while (iss >> tok) {
        raw_tokens.push_back(tok);
    }

    std::vector<std::pair<std::string, int>> result;
    for (size_t i = 0; i < raw_tokens.size(); ++i) {
        std::string t = raw_tokens[i];
        size_t colon = t.find(':');

        if (colon != std::string::npos) {
            std::string t_idx = t.substr(0, colon);
            std::string w_str = t.substr(colon + 1);
            if (w_str.empty() && i + 1 < raw_tokens.size()) {
                w_str = raw_tokens[++i];
            }
            if (MetabolicNetworkData::is_digits(t_idx) && MetabolicNetworkData::is_digits(w_str)) {
                result.push_back(std::make_pair("t" + t_idx, std::stoi(w_str)));
            }
            else {
                std::cerr << "Ostrzezenie (" << context << "): niepoprawny token '" << t
                    << "', luk pominiety\n";
            }
        }
        else if (MetabolicNetworkData::is_digits(t)) {
            if (i + 1 < raw_tokens.size() && raw_tokens[i + 1][0] == ':') {
                std::string w_str = raw_tokens[i + 1].substr(1);
                ++i;
                if (w_str.empty() && i + 1 < raw_tokens.size()) {
                    w_str = raw_tokens[++i];
                }
                int w = 1;
                if (MetabolicNetworkData::is_digits(w_str)) {
                    w = std::stoi(w_str);
                }
                else {
                    std::cerr << "Ostrzezenie (" << context << "): niepoprawna waga luku do t" << t
                        << ", przyjeto 1\n";
                }
                result.push_back(std::make_pair("t" + t, w));
            }
            else {
                result.push_back(std::make_pair("t" + t, 1));
            }
        }
        else {
            std::cerr << "Ostrzezenie (" << context << "): nierozpoznany token '" << t
                << "', pominiety\n";
        }
    }
    return result;
}

MetabolicNetworkData load_from_pnt(const std::string& filepath) {
    MetabolicNetworkData net;
    std::ifstream file(filepath.c_str());
    if (!file.is_open()) {
        throw std::runtime_error("Nie mozna otworzyc pliku: " + filepath);
    }

    int section = 0;
    std::map<std::string, std::set<std::string>> subs_map, prods_map;
    std::map<std::string, std::map<std::string, int>> sub_w, prod_w;
    std::map<std::string, std::string> trans_names;
    std::set<std::string> all_tids;

    std::string line;
    while (std::getline(file, line)) {
        std::string s = MetabolicNetworkData::trim(line);
        if (s.empty()) continue;

        if (s[0] == 'P' && s.find("PRE,POST") != std::string::npos) {
            section = 1;
            continue;
        }
        else if (s[0] == '@') {
            section++;
            continue;
        }
        else if (s.find("place nr.") == 0 || s.find("trans nr.") == 0) {
            continue;
        }

        if (section == 1) {
            std::string pre_str = s, post_str = "";
            size_t comma_pos = s.find(',');
            if (comma_pos != std::string::npos) {
                pre_str = s.substr(0, comma_pos);
                post_str = s.substr(comma_pos + 1);
            }

            std::istringstream iss(pre_str);
            std::string p_idx, marking;
            if (!(iss >> p_idx >> marking)) continue;
            if (!MetabolicNetworkData::is_digits(p_idx)) continue;

            std::string pid = "p" + p_idx;
            net.add_place(pid);

            std::string rest_pre;
            std::getline(iss, rest_pre);

            std::vector<std::pair<std::string, int>> pre_list = parse_pnt_tokens(rest_pre, "miejsce " + pid + ", PRE");
            for (size_t i = 0; i < pre_list.size(); ++i) {
                std::string tid = pre_list[i].first;
                int w = pre_list[i].second;
                prods_map[tid].insert(pid);
                prod_w[tid][pid] = w;
                all_tids.insert(tid);
            }

            std::vector<std::pair<std::string, int>> post_list = parse_pnt_tokens(post_str, "miejsce " + pid + ", POST");
            for (size_t i = 0; i < post_list.size(); ++i) {
                std::string tid = post_list[i].first;
                int w = post_list[i].second;
                subs_map[tid].insert(pid);
                sub_w[tid][pid] = w;
                all_tids.insert(tid);
            }
        }
        else if (section == 2 || section == 3) {
            size_t colon = s.find(':');
            if (colon != std::string::npos) {
                std::string idx_str = MetabolicNetworkData::trim(s.substr(0, colon));
                if (MetabolicNetworkData::is_digits(idx_str)) {
                    std::istringstream iss(s.substr(colon + 1));
                    std::string obj_name;
                    if (iss >> obj_name) {
                        if (section == 2) {
                            net.add_place("p" + idx_str, obj_name);
                        }
                        else {
                            std::string tid = "t" + idx_str;
                            trans_names[tid] = obj_name;
                            all_tids.insert(tid);
                        }
                    }
                }
            }
        }
    }

    for (std::set<std::string>::const_iterator it = all_tids.begin(); it != all_tids.end(); ++it) {
        std::string tid = *it;
        std::string t_name = trans_names.count(tid) ? trans_names[tid] : tid;
        net.add_reaction(tid, subs_map[tid], prods_map[tid], t_name, sub_w[tid], prod_w[tid]);
    }

    net.build_indices();
    return net;
}

MetabolicNetworkData load_network(const std::string& filepath) {
    size_t dot = filepath.find_last_of('.');
    std::string ext = (dot != std::string::npos) ? filepath.substr(dot) : "";
    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

    if (ext == ".pnt") {
        return load_from_pnt(filepath);
    }
    throw std::invalid_argument("Nieobslugiwany format pliku: " + ext);
}


// ===========================================================================
// CZĘŚĆ 2: ALGORYTM TRD
// ===========================================================================
//
// Jak program rozumie sieć Petriego z pliku .pnt:
//   miejsce            = metabolit (id z loadera, np. "p12"; nazwa w places[id])
//   tranzycja          = reakcja
//   łuk miejsce->tranz = metabolit jest substratem reakcji
//   łuk tranz->miejsce = metabolit jest produktem reakcji
// Używana jest wyłącznie topologia (które metabolity wchodzą i wychodzą z reakcji),
// tak jak w modelu z artykułu (Sekcja 1). Ignorowane są: wagi łuków
// (sub_weights / prod_weights), znakowanie początkowe, pojemności i czasy.
// Nie ma też semantyki żetonów: metabolit użyty przez reakcję nie jest
// "zużywany", a źródła są dostępne w nieograniczonej ilości.
// Tranzycje bez miejsc wejściowych (dopływ z zewnątrz) i bez miejsc wyjściowych
// (odpływ) są pomijane przez buildNetwork: ich rola, czyli oznaczenie źródeł,
// jest już zapisana w zbiorze sources z loadera.
//
// Struktura Reaction jest wspólna z loaderem (rid, substrates, products...).

using Metabolite = string;
using MetaboliteSet = set<Metabolite>;
using SetCollection = vector<MetaboliteSet>;

struct Network {
    vector<Reaction> reactions;          // indeks w wektorze = id reakcji dla TRD

    MetaboliteSet externalMetabolites;   // zbiór źródeł S (z loadera: sources)
    MetaboliteSet targets;               // zbiór celów T

    // producers[m] = indeksy reakcji r takich, że m ∈ Prod(r).
    // Budowane w buildNetwork(), więc findProducingReactions może po prostu
    // czytać z tej mapy.
    map<Metabolite, vector<int>> producers;
};


// ---------------------------------------------------------------------------
// Operacje na zbiorach i kolekcjach zbiorów
// ---------------------------------------------------------------------------
//
// Uwaga: pusta kolekcja {} oznacza "brak rozwiązań", a kolekcja {∅}
// (jeden pusty zbiór) oznacza "jedno rozwiązanie: nic nie trzeba dostarczać".
// To dwie różne rzeczy i wszystkie funkcje poniżej traktują je inaczej.

// Suma dwóch zbiorów: A ∪ B.
// std::set trzyma elementy posortowane, więc można użyć std::set_union,
// który scala dwa posortowane zakresy w czasie liniowym.
MetaboliteSet setUnion(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_union(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

// Różnica dwóch zbiorów: A \ B (elementy A, których nie ma w B).
MetaboliteSet setDifference(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_difference(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

// Sprawdzenie, czy A zawiera się w B: A ⊆ B.
// Zbiór pusty jest podzbiorem każdego zbioru, a każdy zbiór jest
// swoim własnym podzbiorem (A ⊆ A).
bool isSubset(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    return std::includes(B.begin(), B.end(), A.begin(), A.end());
}

// Porównanie pomocnicze dla minimalize: najpierw rosnąco po liczności,
// przy równej liczności leksykograficznie (żeby wynik był deterministyczny).
static bool smallerFirst(const MetaboliteSet& a, const MetaboliteSet& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
}

// Usuwanie zbiorów nieminimalnych: zostają tylko te zbiory kolekcji,
// które nie są nadzbiorem żadnego innego jej zbioru. Duplikaty też znikają
// (zostaje jeden egzemplarz).
//
// Metoda: posortuj rosnąco po liczności, potem przechodź po kolei i zachowuj
// zbiór tylko wtedy, gdy żaden z już zachowanych nie jest jego podzbiorem.
// Zbiór może być nadzbiorem tylko zbioru mniejszego lub równego, a takie
// stoją wcześniej w posortowanej kolejności. Równy zbiór (duplikat) też
// jest "podzbiorem", więc duplikat odpada.
// Wejście nie jest zmieniane (pracujemy na kopii).
SetCollection minimalize(
    const SetCollection& collection
) {
    SetCollection sorted = collection;
    std::sort(sorted.begin(), sorted.end(), smallerFirst);

    SetCollection result;
    for (size_t i = 0; i < sorted.size(); ++i) {
        bool dominated = false;
        for (size_t j = 0; j < result.size(); ++j) {
            if (isSubset(result[j], sorted[i])) {
                dominated = true;
                break;
            }
        }
        if (!dominated) result.push_back(sorted[i]);
    }
    return result;
}

// Łączenie dwóch kolekcji zbiorów:
//   crossUnions(A, B) = minimalne spośród { a ∪ b : a ∈ A, b ∈ B }.
//  - Jeśli A lub B jest puste ({} = brak rozwiązań), wynik jest pusty.
//  - Element neutralny to {∅}: crossUnions(A, {∅}) = minimalize(A).
// Wywołanie minimalize na wyniku jest bezpieczne (nadzbiór w kolekcji nigdy
// nie da minimalnego rozwiązania po dalszych sumach) i ogranicza rozmiar
// kolekcji, który inaczej rósłby jak |A|·|B| przy każdym metabolicie celu.
SetCollection crossUnions(
    const SetCollection& A,
    const SetCollection& B
) {
    SetCollection result;
    for (size_t i = 0; i < A.size(); ++i) {
        for (size_t j = 0; j < B.size(); ++j) {
            result.push_back(setUnion(A[i], B[j]));
        }
    }
    return minimalize(result);
}


// ---------------------------------------------------------------------------
// Operacje na sieci
// ---------------------------------------------------------------------------

// Odbudowuje indeks network.producers (metabolit -> reakcje, które go produkują)
// na podstawie network.reactions. Wywołać po każdej zmianie listy reakcji.
void buildProducersIndex(Network& network) {
    network.producers.clear();
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const MetaboliteSet& products = network.reactions[i].products;
        for (MetaboliteSet::const_iterator p = products.begin(); p != products.end(); ++p) {
            network.producers[*p].push_back(static_cast<int>(i));
        }
    }
}

// Znajdowanie reakcji produkujących dany metabolit.
// Zwraca indeksy reakcji r (w network.reactions) takich, że metabolite ∈ Prod(r),
// w kolejności rosnącej. Dla metabolitu, którego nikt nie produkuje (np. źródło)
// albo którego w ogóle nie ma w sieci, zwraca pusty wektor.
// Czyta z gotowego indeksu network.producers, więc nie przegląda wszystkich
// reakcji. Używa find zamiast operator[], bo network jest const, a operator[]
// dopisałby pusty wpis do mapy.
vector<int> findProducingReactions(
    const Network& network,
    const Metabolite& metabolite
) {
    map<Metabolite, vector<int> >::const_iterator it = network.producers.find(metabolite);
    if (it == network.producers.end()) return vector<int>();
    return it->second;
}

// Sprawdzanie minimalności zbioru brakujących substratów reakcji (Lemat 10).
//
// "Brakujące substraty" reakcji r przy dostępnym zbiorze A to Subs(r) \ A.
// Reakcja r produkująca metabolit `metabolite` jest minimalna, gdy żadna inna
// reakcja produkująca TEN SAM metabolit nie ma brakujących substratów będących
// jej właściwym podzbiorem. Taką r' można pominąć w RDecomp: każde jej
// rozwiązanie jest nadzbiorem rozwiązania reakcji o mniejszym zbiorze braków.
//
// ZMIANA SYGNATURY względem szkieletu: doszedł parametr `metabolite`.
// Bez niego nie wiadomo, z którymi reakcjami porównywać, a porównanie zależy
// od metabolitu. Przykład: reakcja r produkuje metabolity x i y. Dla x może
// być minimalna, a dla y już nie, jeśli inna reakcja produkująca y nie ma
// wtedy żadnych braków. Funkcja bez metabolitu nie odróżniłaby tych przypadków.
//
// Remisy: gdy dwie reakcje mają identyczne zbiory braków, jedna z nich
// musi zostać (Lemat 10 działa w obie strony). Zostaje ta o mniejszym
// indeksie, więc z grupy równych dokładnie jedna jest minimalna.
//
// Warunek wstępny: reaction reactionId produkuje metabolite, w przeciwnym
// razie rzuca std::invalid_argument. Zły reactionId rzuca std::out_of_range.
bool isReactionMinimal(
    const Network& network,
    int reactionId,
    const Metabolite& metabolite,
    const MetaboliteSet& available
) {
    const Reaction& r = network.reactions.at(reactionId);
    if (r.products.count(metabolite) == 0) {
        throw std::invalid_argument("Reakcja " + r.rid + " nie produkuje " + metabolite);
    }

    const MetaboliteSet missing = setDifference(r.substrates, available);
    const vector<int> competitors = findProducingReactions(network, metabolite);

    for (size_t i = 0; i < competitors.size(); ++i) {
        const int other = competitors[i];
        if (other == reactionId) continue;

        const MetaboliteSet otherMissing =
            setDifference(network.reactions[other].substrates, available);

        // other ma ściśle mniej braków (właściwy podzbiór) -> reactionId odpada
        if (otherMissing.size() < missing.size() && isSubset(otherMissing, missing)) {
            return false;
        }
        // remis: te same braki, wygrywa reakcja o mniejszym indeksie
        if (otherMissing == missing && other < reactionId) {
            return false;
        }
    }
    return true;
}


// ---------------------------------------------------------------------------
// Fabryki (Sekcja 2.3, Twierdzenie 2)
// ---------------------------------------------------------------------------
//
// Zbiór reakcji F jest fabryką z X do T, gdy T ∪ Subs(F) ⊆ X ∪ Prod(F):
// każdy substrat reakcji z F jest w X albo jest produkowany przez F, a każdy cel
// jest w X albo jest produkowany przez F.

// Maksymalna fabryka Fmax dla zbioru X: największy zbiór reakcji F spełniający
// warunek wykonalności Subs(F) ⊆ X ∪ Prod(F).
//
// Wg dowodu Twierdzenia 2: F0 = R, F(i+1) = Reac(X ∪ Prod(F(i))), aż do punktu
// stałego. Zamiast wielokrotnie przeglądać wszystkie reakcje, usuwamy je
// kolejką: reakcja odpada, gdy któryś jej substrat nie jest w X ani nie ma już
// producenta w F. Usunięcie reakcji może pozbawić producenta jej produkty,
// co usuwa kolejne reakcje. Wynik jest taki sam, ale czas jest liniowy
// względem rozmiaru sieci.
//
// `candidates` zawęża rozważane reakcje do podanych indeksów (reszta sieci jest
// pomijana). Zwraca indeksy reakcji z Fmax w kolejności jak w `candidates`.
// Uwaga: fabryka może zawierać cykl, który podtrzymuje się sam (np. dwa kierunki
// odwracalnej reakcji), bo substrat produkowany przez F jest wykonalny.
vector<int> computeMaximalFactory(
    const Network& network,
    const MetaboliteSet& X,
    const vector<int>& candidates
) {
    const size_t n = candidates.size();
    vector<bool> inFactory(n, true);
    map<Metabolite, int> producersLeft;            // ile reakcji z F produkuje metabolit
    map<Metabolite, vector<size_t> > consumers;    // pozycje w candidates zużywające metabolit

    for (size_t i = 0; i < n; ++i) {
        const Reaction& r = network.reactions[candidates[i]];
        for (MetaboliteSet::const_iterator p = r.products.begin(); p != r.products.end(); ++p)
            ++producersLeft[*p];
        for (MetaboliteSet::const_iterator s = r.substrates.begin(); s != r.substrates.end(); ++s)
            consumers[*s].push_back(i);
    }

    // Metabolit jest dostępny, gdy jest w X albo ma jeszcze producenta w F.
    auto available = [&](const Metabolite& m) -> bool {
        if (X.count(m)) return true;
        map<Metabolite, int>::const_iterator it = producersLeft.find(m);
        return it != producersLeft.end() && it->second > 0;
        };

    vector<size_t> toRemove;
    for (size_t i = 0; i < n; ++i) {
        const Reaction& r = network.reactions[candidates[i]];
        for (MetaboliteSet::const_iterator s = r.substrates.begin(); s != r.substrates.end(); ++s) {
            if (!available(*s)) {
                inFactory[i] = false;
                toRemove.push_back(i);
                break;
            }
        }
    }

    while (!toRemove.empty()) {
        const size_t i = toRemove.back();
        toRemove.pop_back();
        const Reaction& r = network.reactions[candidates[i]];
        for (MetaboliteSet::const_iterator p = r.products.begin(); p != r.products.end(); ++p) {
            if (--producersLeft[*p] == 0 && !X.count(*p)) {
                const vector<size_t>& users = consumers[*p];
                for (size_t k = 0; k < users.size(); ++k) {
                    if (inFactory[users[k]]) {
                        inFactory[users[k]] = false;
                        toRemove.push_back(users[k]);
                    }
                }
            }
        }
    }

    vector<int> result;
    for (size_t i = 0; i < n; ++i)
        if (inFactory[i]) result.push_back(candidates[i]);
    return result;
}

// Maksymalna fabryka liczona po wszystkich reakcjach sieci.
vector<int> computeMaximalFactory(const Network& network, const MetaboliteSet& X) {
    vector<int> all(network.reactions.size());
    for (size_t i = 0; i < all.size(); ++i) all[i] = static_cast<int>(i);
    return computeMaximalFactory(network, X, all);
}


// ---------------------------------------------------------------------------
// Przygotowanie sieci (Sekcje 4 i 5.1)
// ---------------------------------------------------------------------------
//
// TRD zakłada, że (i) żadne źródło nie jest produktem reakcji, (ii) każda
// reakcja należy do jakiejś fabryki ze źródeł, oraz (z Sekcji 5.1), że sieć nie
// ma "złych cykli". Trzy funkcje poniżej doprowadzają sieć do tego stanu,
// nie zmieniając zbioru prekursorów celu (poza usunięciem fałszywych rozwiązań
// ze złych cykli).

// Zamienia nazwę metabolitu w zbiorze (jeśli występuje).
static void renameInSet(MetaboliteSet& s, const Metabolite& from, const Metabolite& to) {
    if (s.erase(from) > 0) s.insert(to);
}

// Zamienia nazwę metabolitu w mapie wag (jeśli występuje).
static void renameInWeights(map<string, int>& w, const Metabolite& from, const Metabolite& to) {
    map<string, int>::iterator it = w.find(from);
    if (it == w.end()) return;
    const int value = it->second;
    w.erase(it);
    w[to] = value;
}

// Krok 1 z Sekcji 4: źródła nie są produktami.
// Dla każdego źródła x, które jest produktem co najmniej jednej reakcji:
//  - zmień nazwę x na x' we WSZYSTKICH reakcjach (jako substrat i produkt)
//    oraz w zbiorze celów,
//  - dodaj nową reakcję o substracie x (nowy metabolit) i produkcie x'.
// Zbiór źródeł pozostaje taki sam: x oznacza teraz nowy metabolit, który
// jest tylko substratem dodanej reakcji. Reakcja nosi id "zrodlo_<x>".
// Nazwa x' to x z apostrofem; jeśli taka nazwa już istnieje, dopisywane są
// kolejne apostrofy.
void makeSourcesNotProducts(Network& network) {
    buildProducersIndex(network);

    // Dopisujemy elementy bezposrednio do `used` (bez kopiowania zbioru w kazdym kroku).
    MetaboliteSet used = network.externalMetabolites;
    used.insert(network.targets.begin(), network.targets.end());
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const Reaction& r = network.reactions[i];
        used.insert(r.substrates.begin(), r.substrates.end());
        used.insert(r.products.begin(), r.products.end());
    }

    const MetaboliteSet sources = network.externalMetabolites;
    for (MetaboliteSet::const_iterator it = sources.begin(); it != sources.end(); ++it) {
        const Metabolite x = *it;
        if (findProducingReactions(network, x).empty()) continue;

        Metabolite renamed = x + "'";
        while (used.count(renamed)) renamed += "'";
        used.insert(renamed);

        for (size_t i = 0; i < network.reactions.size(); ++i) {
            Reaction& r = network.reactions[i];
            renameInSet(r.substrates, x, renamed);
            renameInSet(r.products, x, renamed);
            renameInWeights(r.sub_weights, x, renamed);
            renameInWeights(r.prod_weights, x, renamed);
        }
        renameInSet(network.targets, x, renamed);

        Reaction feed;
        feed.rid = "zrodlo_" + x;
        feed.name = feed.rid;
        feed.substrates.insert(x);
        feed.products.insert(renamed);
        feed.sub_weights[x] = 1;
        feed.prod_weights[renamed] = 1;
        network.reactions.push_back(feed);
    }

    buildProducersIndex(network);
}

// Krok 2 z Sekcji 4: każda reakcja ma należeć do jakiejś fabryki ze źródeł.
// Liczy maksymalną fabrykę dla X = S i usuwa wszystkie reakcje spoza niej,
// a następnie źródła, które nie występują w żadnej pozostałej reakcji
// ani w celach ("niepołączone metabolity"). Odbudowuje indeks producentów.
void removeUselessReactions(Network& network) {
    const vector<int> keep = computeMaximalFactory(network, network.externalMetabolites);

    vector<Reaction> kept;
    for (size_t i = 0; i < keep.size(); ++i) kept.push_back(network.reactions[keep[i]]);
    network.reactions.swap(kept);

    MetaboliteSet connected = network.targets;
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const Reaction& r = network.reactions[i];
        connected.insert(r.substrates.begin(), r.substrates.end());
        connected.insert(r.products.begin(), r.products.end());
    }
    MetaboliteSet sources;
    for (MetaboliteSet::const_iterator x = network.externalMetabolites.begin();
        x != network.externalMetabolites.end(); ++x) {
        if (connected.count(*x)) sources.insert(*x);
    }
    network.externalMetabolites = sources;

    buildProducersIndex(network);
}

// Sekcja 5.1: usuwanie złych cykli (heurystyka losowa).
//
// Zły cykl to niepusty zbiór reakcji, który podtrzymuje się sam bez żadnego
// wejścia: każdy substrat jest produkowany wewnątrz zbioru (np. dwa kierunki
// odwracalnej reakcji). Pozwala on produkować metabolity "z niczego" i daje
// fałszywe rozwiązania, np. pusty zbiór prekursorów. Formalnie zbiór reakcji ma
// zły cykl, gdy jego maksymalna fabryka dla X = ∅ jest niepusta.
//
// Algorytm z artykułu: M = {cele}, R = ∅. Dopóki istnieje reakcja produkująca
// metabolit z M, której dodanie do R nie tworzy złego cyklu, dodaj losowo
// wybraną taką reakcję do R, a jej substraty do M. Reakcja odrzucona raz
// pozostaje odrzucona, bo dokładanie kolejnych reakcji nie usuwa cyklu.
//
// Zwraca kopię sieci, w której zostały tylko reakcje z R (reakcje
// nieosiągalne wstecz od celów też znikają, TRD i tak ich nie odwiedza).
// Wynik zależy od `seed` (ten sam seed daje ten sam wynik na każdym
// kompilatorze). Jeśli podano `rejectedCount`, zapisuje tam liczbę reakcji
// odrzuconych z powodu złego cyklu; gdy jest 0, wynik nie zależy od kolejności.
// Warunek wstępny: network.producers jest aktualny, a reakcje mają niepuste substraty.
Network removeBadCycles(const Network& network, unsigned seed, int* rejectedCount = 0) {
    std::mt19937 rng(seed);
    const size_t n = network.reactions.size();

    vector<bool> queued(n, false);
    vector<int> chosen;   // R
    vector<int> pool;     // reakcje do rozważenia
    MetaboliteSet M;

    auto addToM = [&](const Metabolite& m) {
        if (!M.insert(m).second) return;
        const vector<int> producers = findProducingReactions(network, m);
        for (size_t i = 0; i < producers.size(); ++i) {
            if (!queued[producers[i]]) {
                queued[producers[i]] = true;
                pool.push_back(producers[i]);
            }
        }
        };

    for (MetaboliteSet::const_iterator t = network.targets.begin(); t != network.targets.end(); ++t)
        addToM(*t);

    int rejected = 0;
    while (!pool.empty()) {
        const size_t pick = rng() % pool.size();
        const int id = pool[pick];
        pool[pick] = pool.back();
        pool.pop_back();

        vector<int> withNew = chosen;
        withNew.push_back(id);
        if (!computeMaximalFactory(network, MetaboliteSet(), withNew).empty()) {
            ++rejected;
            continue;
        }

        chosen.push_back(id);
        const MetaboliteSet& substrates = network.reactions[id].substrates;
        for (MetaboliteSet::const_iterator s = substrates.begin(); s != substrates.end(); ++s)
            addToM(*s);
    }

    std::sort(chosen.begin(), chosen.end());
    Network result = network;
    result.reactions.clear();
    for (size_t i = 0; i < chosen.size(); ++i) result.reactions.push_back(network.reactions[chosen[i]]);
    buildProducersIndex(result);

    if (rejectedCount) *rejectedCount = rejected;
    return result;
}

// Pełne przygotowanie sieci do TRD: usunięcie złych cykli (losowe, zależne od
// seed), potem kroki 1 i 2 z Sekcji 4. Kolejność jest ważna: kroki z Sekcji 4
// muszą być wykonane na sieci, którą dostanie TRD, żeby założenia (i) i (ii)
// naprawdę zachodziły. Wymaga ustawionych network.targets.
Network prepareNetwork(const Network& network, unsigned seed, int* rejectedCount = 0) {
    Network prepared = removeBadCycles(network, seed, rejectedCount);
    makeSourcesNotProducts(prepared);
    removeUselessReactions(prepared);
    return prepared;
}


// ---------------------------------------------------------------------------
// Algorytm TRD (Sekcja 4.5)
// ---------------------------------------------------------------------------
//
// TDecomp(M, A): minimalne zbiory prekursorów zbioru M, gdy dostępne jest A.
// RDecomp(m, A): minimalne zbiory prekursorów metabolitu m, gdy dostępne jest A.
// Całość algorytmu to TDecomp(T, ∅). Sieć musi spełniać założenia z początku
// poprzedniej sekcji (patrz prepareNetwork).
//
// Ostatni parametr włącza przycinanie z Lematu 10 ("Min" w artykule). Bez
// przycinania ("All") wynik jest ten sam, tylko liczony wolniej.

SetCollection TDecomp(
    const Network& network,
    const MetaboliteSet& M,
    const MetaboliteSet& A,
    bool useMinimalityPruning = true
);

SetCollection RDecomp(
    const Network& network,
    const Metabolite& metabolite,
    const MetaboliteSet& A,
    bool useMinimalityPruning = true
);

// Dekompozycja po metabolitach celu (Sekcja 4.2, pkt 1 i Lemat 8).
//   U := {∅}
//   dla każdego m ∈ M:
//     jeśli m ∈ A         -> Pm := {∅}
//     w p.p. jeśli m ∈ S  -> Pm := {{m}}
//     w p.p.              -> Pm := RDecomp(m, A ∪ (M \ {m}))
//     U := CrossUnions(U, Pm)
//   zwróć minimal(U)
// Dodanie M \ {m} do A w wywołaniu RDecomp (Lemat 8) nie zmienia wyniku, tylko
// skraca rekurencję: te metabolity i tak wytworzą równoległe podproblemy.
// Jeśli któreś Pm jest puste (m nie da się wytworzyć), całość też nie ma
// rozwiązań, więc kończymy od razu; wynik jest ten sam co w artykule.
SetCollection TDecomp(
    const Network& network,
    const MetaboliteSet& M,
    const MetaboliteSet& A,
    bool useMinimalityPruning
) {
    SetCollection U(1, MetaboliteSet());   // {∅}

    for (MetaboliteSet::const_iterator it = M.begin(); it != M.end(); ++it) {
        const Metabolite& m = *it;
        SetCollection Pm;

        if (A.count(m)) {
            Pm.push_back(MetaboliteSet());
        }
        else if (network.externalMetabolites.count(m)) {
            Pm.push_back(MetaboliteSet{ m });
        }
        else {
            const MetaboliteSet withOthers = setUnion(A, setDifference(M, MetaboliteSet{ m }));
            Pm = RDecomp(network, m, withOthers, useMinimalityPruning);
        }

        if (Pm.empty()) return SetCollection();
        U = crossUnions(U, Pm);
    }
    return minimalize(U);
}

// Dekompozycja po reakcjach (Sekcja 4.2, pkt 2 i Lemat 9).
//   P := {}
//   dla każdej reakcji r produkującej m z minimalnym Subs(r) \ A:
//     P := P ∪ TDecomp(Subs(r), A ∪ Prod(r))
//   zwróć minimal(P)
// Prod(r) zawiera m, więc zbiór dostępnych metabolitów rośnie z każdym
// wywołaniem. Dzięki temu rekurencja kończy się także w sieciach z cyklami.
// Gdy nikt nie produkuje m, zwraca pustą kolekcję (brak rozwiązań).
SetCollection RDecomp(
    const Network& network,
    const Metabolite& metabolite,
    const MetaboliteSet& A,
    bool useMinimalityPruning
) {
    SetCollection P;
    const vector<int> producers = findProducingReactions(network, metabolite);

    for (size_t i = 0; i < producers.size(); ++i) {
        if (useMinimalityPruning && !isReactionMinimal(network, producers[i], metabolite, A))
            continue;

        const Reaction& r = network.reactions[producers[i]];
        const SetCollection Ur = TDecomp(network, r.substrates, setUnion(A, r.products), useMinimalityPruning);
        P.insert(P.end(), Ur.begin(), Ur.end());
    }
    return minimalize(P);
}


// ---------------------------------------------------------------------------
// Wiele przebiegów (Sekcja 5.3) i wypisywanie wyników
// ---------------------------------------------------------------------------

// Wszystkie minimalne zbiory prekursorów celów network.targets.
//
// Ponieważ usuwanie złych cykli jest losowe, różne przebiegi mogą dać różne
// rozwiązania. Powtarzamy więc przygotowanie sieci (seed = 0, 1, 2, ...) i TRD,
// sumując wyniki, aż przez `patience` kolejnych przebiegów (10 w artykule) nie
// pojawi się nowy zbiór. `maxIterations` to zabezpieczenie przed zbyt długą pracą.
// Jeśli w danej sieci nie ma żadnego złego cyklu, wynik nie zależy od kolejności,
// więc wystarczy jeden przebieg. Na końcu usuwane są zbiory nieminimalne, bo
// zbiór minimalny w jednym przebiegu może być nadzbiorem zbioru z innego.
// Rzuca std::invalid_argument, gdy nie ma celów.
SetCollection enumerateMinimalPrecursorSets(
    const Network& network,
    bool useMinimalityPruning = true,
    int patience = 10,
    int maxIterations = 1000
) {
    if (network.targets.empty()) throw std::invalid_argument("Brak celow (network.targets jest puste)");

    set<MetaboliteSet> found;
    int withoutNew = 0;

    for (int iteration = 0; iteration < maxIterations && withoutNew < patience; ++iteration) {
        int rejected = 0;
        const Network prepared = prepareNetwork(network, static_cast<unsigned>(iteration), &rejected);
        const SetCollection result = TDecomp(prepared, prepared.targets, MetaboliteSet(), useMinimalityPruning);

        bool anyNew = false;
        for (size_t i = 0; i < result.size(); ++i)
            if (found.insert(result[i]).second) anyNew = true;
        withoutNew = anyNew ? 0 : withoutNew + 1;

        if (rejected == 0) break;
    }
    return minimalize(SetCollection(found.begin(), found.end()));
}

// Nazwa do wyświetlenia: czytelna nazwa z pliku, a gdy różni się od id, z id
// w nawiasie, np. "Place0 (p0)".
static string displayName(const MetabolicNetworkData& data, const Metabolite& id) {
    map<string, string>::const_iterator it = data.places.find(id);
    if (it == data.places.end() || it->second == id) return id;
    return it->second + " (" + id + ")";
}

// Wypisuje zbiory prekursorów, jeden w linii, od najmniejszych.
void printCollection(ostream& out, const SetCollection& sets, const MetabolicNetworkData& data) {
    if (sets.empty()) {
        out << "Brak zbiorow prekursorow (cel nie jest osiagalny ze zrodel).\n";
        return;
    }

    SetCollection sorted = sets;
    std::sort(sorted.begin(), sorted.end(), smallerFirst);

    out << "Minimalne zbiory prekursorow (" << sorted.size() << "):\n";
    for (size_t i = 0; i < sorted.size(); ++i) {
        out << "  " << (i + 1) << ". {";
        bool first = true;
        for (MetaboliteSet::const_iterator m = sorted[i].begin(); m != sorted[i].end(); ++m) {
            if (!first) out << ", ";
            out << displayName(data, *m);
            first = false;
        }
        out << "}";
        if (sorted[i].empty()) out << "  (cel osiagalny bez zadnych zrodel)";
        out << "\n";
    }
}


// ===========================================================================
// CZĘŚĆ 3: ŁĄCZNIK Z LOADEREM I MAIN
// ===========================================================================

// Przepisuje dane z loadera do struktury Network używanej przez TRD:
//  - reakcje z mapy (rid -> Reaction) trafiają do wektora, z dwoma filtrami
//    opisanymi niżej,
//  - externalMetabolites := data.sources,
//  - indeks producentów budowany od zera.
// Cele (targets) ustawia się osobno, bo plik sieci ich nie zawiera.
//
// Filtry (dane loadera pozostają nietknięte, zmiany dotyczą tylko kopii):
//  1. Reakcje bez substratów (tranzycje wejściowe)
//     są pomijane. Ich jedyna rola, czyli oznaczenie metabolitu jako źródła,
//     jest już zapisana w data.sources. Zostawione w sieci łamałyby założenie
//     z Sekcji 4, że źródła nie są produktami żadnej reakcji.
//  2. Reakcje bez produktów (tranzycje wyjściowe/ujścia)
//     są pomijane. Nic nie produkują, więc nie mogą wystąpić w żadnej
//     minimalnej fabryce, a w findProducingReactions nigdy się nie pojawią.
// Pętle własne i inne zamknięte cykle bez wejścia usuwa dopiero removeBadCycles.
Network buildNetwork(const MetabolicNetworkData& data) {
    Network net;

    for (map<string, Reaction>::const_iterator it = data.reactions.begin();
        it != data.reactions.end(); ++it) {
        if (it->second.substrates.empty()) continue;
        if (it->second.products.empty()) continue;
        net.reactions.push_back(it->second);
    }

    net.externalMetabolites = data.sources;
    buildProducersIndex(net);
    return net;
}

// Zamienia id lub nazwę miejsca podaną przez użytkownika na id metabolitu.
static Metabolite resolveMetabolite(const MetabolicNetworkData& data, const string& token) {
    const string t = MetabolicNetworkData::trim(token);
    if (data.places.count(t)) return t;
    map<string, string>::const_iterator it = data.name_to_pid.find(t);
    if (it != data.name_to_pid.end()) return it->second;
    throw std::invalid_argument("Nie znaleziono celu: " + t);
}

static void printUsage() {
    cout << "Wyznaczanie minimalnych zbiorow prekursorow (algorytm TRD)\n"
        << "\n"
        << "Uzycie:  program plik.pnt cel1 [cel2 ...]\n"
        << "  plik.pnt   siec Petriego (miejsca = metabolity, tranzycje = reakcje)\n"
        << "  cel        id miejsca (np. p12) albo jego nazwa z pliku (np. Place12)\n"
        << "\n"
        << "Bez argumentow program zapyta o nazwe pliku, a potem o cele.\n";
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 1) {
            const string first = argv[1];
            if (first == "--help" || first == "-h" || first == "/?") {
                printUsage();
                return 0;
            }
        }

        string plik;

        if (argc > 1) {
            plik = argv[1];
        }
        else {
            cout << "Podaj nazwe pliku: ";
            getline(cin, plik);
            plik = MetabolicNetworkData::trim(plik);
        }

        const MetabolicNetworkData siec = load_network(plik);

        cout << "wczytano plik: " << plik << "\n";
        cout << "miejsca:   " << siec.places.size() << "\n";
        cout << "tranzycje:  " << siec.reactions.size() << "\n";
        cout << "zrodla:   " << siec.sources.size() << "\n";

        // Cele: kolejne argumenty (id miejsca albo nazwa); bez argumentow program pyta o nie.
        vector<string> tokens;
        for (int i = 2; i < argc; ++i) tokens.push_back(argv[i]);
        if (tokens.empty()) {
            cout << "Podaj cele (id lub nazwy oddzielone spacjami): ";
            string line;
            getline(cin, line);
            istringstream iss(line);
            string token;
            while (iss >> token) tokens.push_back(token);
        }
        if (tokens.empty()) {
            cout << "Nie podano celu.\n";
            return 0;
        }

        Network network = buildNetwork(siec);
        for (size_t i = 0; i < tokens.size(); ++i)
            network.targets.insert(resolveMetabolite(siec, tokens[i]));

        cout << "cele:      ";
        for (MetaboliteSet::const_iterator t = network.targets.begin(); t != network.targets.end(); ++t)
            cout << displayName(siec, *t) << " ";
        cout << "\n\n";

        printCollection(cout, enumerateMinimalPrecursorSets(network), siec);
    }
    catch (const exception& e) {
        cerr << "Blad: " << e.what() << "\n";
        return 1;
    }

    return 0;
}