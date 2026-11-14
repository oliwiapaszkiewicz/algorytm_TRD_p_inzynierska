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
#include <stdexcept>

using namespace std;

// ===========================================================================
// CZĘŚĆ 1: LOADER SIECI 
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


std::vector<std::pair<std::string, int>> parse_pnt_tokens(const std::string& text_part) {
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
        }
        else if (MetabolicNetworkData::is_digits(t)) {
            if (i + 1 < raw_tokens.size() && raw_tokens[i + 1][0] == ':') {
                std::string w_str = raw_tokens[i + 1].substr(1);
                ++i;
                if (w_str.empty() && i + 1 < raw_tokens.size()) {
                    w_str = raw_tokens[++i];
                }
                int w = MetabolicNetworkData::is_digits(w_str) ? std::stoi(w_str) : 1;
                result.push_back(std::make_pair("t" + t, w));
            }
            else {
                result.push_back(std::make_pair("t" + t, 1));
            }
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

            std::vector<std::pair<std::string, int>> pre_list = parse_pnt_tokens(rest_pre);
            for (size_t i = 0; i < pre_list.size(); ++i) {
                std::string tid = pre_list[i].first;
                int w = pre_list[i].second;
                prods_map[tid].insert(pid);
                prod_w[tid][pid] = w;
                all_tids.insert(tid);
            }

            std::vector<std::pair<std::string, int>> post_list = parse_pnt_tokens(post_str);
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
// CZĘŚĆ 2: SZKIELET TRD
// ===========================================================================
//
// Metabolit to identyfikator miejsca z loadera (np. "p12"), czyli klucz w
// MetabolicNetworkData::places. Czytelną nazwę dostaniesz z
// MetabolicNetworkData::places[id] (przy wypisywaniu wyników).
//
// Struktura Reaction jest wspólna z loaderem (rid, substrates, products...).
// Wagi (sub_weights / prod_weights) TRD ignoruje, bo model jest czysto
// topologiczny (artykuł, Sekcja 1).

using Metabolite = string;
using MetaboliteSet = set<Metabolite>;
using SetCollection = vector<MetaboliteSet>;

struct Network {
    vector<Reaction> reactions;          

    MetaboliteSet externalMetabolites;   
    MetaboliteSet targets;               
    map<Metabolite, vector<int>> producers;
};


// ---------------------------------------------------------------------------
// Operacje na zbiorach i kolekcjach zbiorów
// ---------------------------------------------------------------------------

MetaboliteSet setUnion(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_union(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

MetaboliteSet setDifference(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_difference(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

bool isSubset(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    return std::includes(B.begin(), B.end(), A.begin(), A.end());
}

bool isMinimal(
    const MetaboliteSet& candidate,
    const SetCollection& collection
) {
    for (size_t i = 0; i < collection.size(); ++i) {
        const MetaboliteSet& other = collection[i];
        if (other.size() < candidate.size() && isSubset(other, candidate)) {
            return false;
        }
    }
    return true;
}

// Porównanie pomocnicze dla minimalize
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

// Znajdowanie reakcji produkujących dany metabolit.
// Zwraca indeksy reakcji r (w network.reactions) takich, że metabolite ∈ Prod(r),
// w kolejności rosnącej. Dla metabolitu, którego nikt nie produkuje (np. źródło)
// albo którego w ogóle nie ma w sieci, zwraca pusty wektor.
// Czyta z gotowego indeksu network.producers (budowanego w buildNetwork),
// więc nie przegląda wszystkich reakcji. Używa find zamiast operator[], bo
// network jest const, a operator[] dopisałby pusty wpis do mapy.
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
// od metabolitu. Przykład z proba.pnt: t6 produkuje p5 i p6. Dla p5 jest
// minimalna (konkuruje z t8), ale przy A = {p4} dla p6 już nie (t5 ma wtedy
// zero braków). Funkcja bez metabolitu nie odróżniłaby tych przypadków.
//
// Remisy: gdy dwie reakcje mają identyczne zbiory braków, jedna z nich
// musi zostać (obie dają te same rozwiązania). Zostaje ta o mniejszym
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

SetCollection TDecomp(
    const Network& network,
    const MetaboliteSet& M,
    const MetaboliteSet& A
);

SetCollection RDecomp(
    const Network& network,
    const Metabolite& metabolite,
    const MetaboliteSet& A
);


// ===========================================================================
// CZĘŚĆ 3: ŁĄCZNIK I MAIN
// ===========================================================================

// Przepisuje dane z loadera do struktury Network używanej przez TRD:
//  - reakcje z mapy (rid -> Reaction) trafiają do wektora, z trzema filtrami
//    opisanymi niżej,
//  - externalMetabolites := data.sources,
//  - producers budowane od zera z substratów/produktów reakcji.
// Cele (targets) ustawia się osobno, bo plik sieci ich nie zawiera.
//
// Filtry (dane loadera pozostają nietknięte, zmiany dotyczą tylko kopii):
//  1. Pętla własna: metabolit, który reakcja zużywa i jednocześnie produkuje,
//     jest usuwany z jej produktów. Reakcja nie "wytwarza" go z niczego
//     (to najprostszy zły cykl z Sekcji 5.1 artykułu).
//  2. Reakcje bez substratów (tranzycje wejściowe, np. t0..t4 w proba.pnt)
//     są pomijane. Ich jedyna rola, czyli oznaczenie metabolitu jako źródła,
//     jest już zapisana w data.sources. Zostawione w sieci łamałyby założenie
//     z Sekcji 4, że źródła nie są produktami żadnej reakcji.
//  3. Reakcje bez produktów (tranzycje wyjściowe/ujścia, np. t9, t10, t12)
//     są pomijane. Nic nie produkują, więc nie mogą wystąpić w żadnej
//     minimalnej fabryce, a w findProducingReactions nigdy się nie pojawią.
Network buildNetwork(const MetabolicNetworkData& data) {
    Network net;

    for (map<string, Reaction>::const_iterator it = data.reactions.begin();
        it != data.reactions.end(); ++it) {
        Reaction r = it->second;   // kopia, żeby nie zmieniać danych loadera

        // Filtr 1: pętle własne
        for (MetaboliteSet::const_iterator s = r.substrates.begin();
            s != r.substrates.end(); ++s) {
            r.products.erase(*s);
            r.prod_weights.erase(*s);
        }

        // Filtry 2 i 3
        if (r.substrates.empty()) continue;
        if (r.products.empty()) continue;

        net.reactions.push_back(r);
    }

    net.externalMetabolites = data.sources;

    for (size_t i = 0; i < net.reactions.size(); ++i) {
        const Reaction& r = net.reactions[i];
        for (MetaboliteSet::const_iterator p = r.products.begin();
            p != r.products.end(); ++p) {
            net.producers[*p].push_back(static_cast<int>(i));
        }
    }

    return net;
}

// ---------------------------------------------------------------------------
// Testy
// ---------------------------------------------------------------------------

static int runTests(const string& pntPath) {
    const MetabolicNetworkData data = load_network(pntPath);
    const Network net = buildNetwork(data);

    int totalFailed = 0;
    int sectionFailed = 0;
    string current;
    vector<string> messages;

    auto endSection = [&]() {
        if (current.empty()) return;
        cout << (sectionFailed == 0 ? "  OK    " : "  BLAD  ") << current << "\n";
        for (size_t i = 0; i < messages.size(); ++i) cout << "          - " << messages[i] << "\n";
        totalFailed += sectionFailed;
        sectionFailed = 0;
        messages.clear();
        };
    auto section = [&](const string& name) {
        endSection();
        current = name;
        };
    auto check = [&](bool ok, const string& what) {
        if (!ok) {
            ++sectionFailed;
            messages.push_back(what);
        }
        };

    auto asSet = [](const SetCollection& c) -> set<MetaboliteSet> {
        return set<MetaboliteSet>(c.begin(), c.end());
        };
    auto idOf = [](const Network& net, const string& rid) -> int {
        for (size_t i = 0; i < net.reactions.size(); ++i)
            if (net.reactions[i].rid == rid) return static_cast<int>(i);
        return -1;
        };
    auto ridsOf = [](const Network& net, const vector<int>& ids) -> set<string> {
        set<string> result;
        for (size_t i = 0; i < ids.size(); ++i) result.insert(net.reactions[ids[i]].rid);
        return result;
        };

    const MetaboliteSet empty;
    const MetaboliteSet a{ "a" }, b{ "b" }, ab{ "a", "b" }, bc{ "b", "c" }, ac{ "a", "c" }, abc{ "a", "b", "c" };
    const SetCollection noSolutions;                      // {}  = brak rozwiązań
    const SetCollection onlyEmpty(1, MetaboliteSet());    // {∅} = nic nie trzeba dostarczać

    cout << "Testy:\n";

    section("setUnion");
    check(setUnion(ab, bc) == abc, "{a,b} u {b,c} = {a,b,c}");
    check(setUnion(ab, empty) == ab, "A u pusty = A");
    check(setUnion(empty, ab) == ab, "pusty u A = A");
    check(setUnion(empty, empty) == empty, "pusty u pusty = pusty");
    check(setUnion(ab, ab) == ab, "A u A = A");

    section("setDifference");
    check(setDifference(abc, b) == ac, "{a,b,c} \\ {b} = {a,c}");
    check(setDifference(ab, ab) == empty, "A \\ A = pusty");
    check(setDifference(empty, ab) == empty, "pusty \\ A = pusty");
    check(setDifference(ab, empty) == ab, "A \\ pusty = A");
    check(setDifference(ab, bc) == a, "{a,b} \\ {b,c} = {a}");

    section("isSubset");
    check(isSubset(empty, ab), "pusty jest podzbiorem kazdego zbioru");
    check(isSubset(empty, empty), "pusty jest podzbiorem pustego");
    check(isSubset(a, ab), "{a} <= {a,b}");
    check(isSubset(ab, ab), "A <= A");
    check(!isSubset(ac, ab), "{a,c} nie jest podzbiorem {a,b}");
    check(!isSubset(ab, a), "wiekszy nie jest podzbiorem mniejszego");
    check(!isSubset(a, empty), "niepusty nie jest podzbiorem pustego");

    section("isMinimal");
    const SetCollection col{ a, bc };
    check(!isMinimal(ab, col), "{a,b} nie jest minimalny, bo {a} jest jego podzbiorem");
    check(isMinimal(a, col), "{a} jest minimalny (rownosc go nie wyklucza)");
    check(isMinimal(b, col), "{b} jest minimalny");
    check(isMinimal(empty, col), "pusty jest minimalny");
    check(!isMinimal(a, SetCollection{ empty, a }), "gdy w kolekcji jest pusty, nic niepustego nie jest minimalne");
    check(isMinimal(a, noSolutions), "wzgledem pustej kolekcji kazdy zbior jest minimalny");

    section("minimalize");
    const SetCollection in{ MetaboliteSet{"1"}, MetaboliteSet{"1", "2"}, MetaboliteSet{"3"}, MetaboliteSet{"1"} };
    check(asSet(minimalize(in)) == asSet(SetCollection{ MetaboliteSet{"1"}, MetaboliteSet{"3"} }) &&
        minimalize(in).size() == 2, "{{1},{1,2},{3},{1}} = {{1},{3}}");
    check(in.size() == 4, "nie zmienia wejscia");
    check(minimalize(noSolutions).empty(), "{} = {}");
    check(asSet(minimalize(SetCollection{ empty, a })) == asSet(onlyEmpty), "{pusty,{a}} = {pusty}");
    check(minimalize(onlyEmpty).size() == 1, "{pusty} zostaje {pusty}");
    check(minimalize(SetCollection{ a, a, a }).size() == 1, "duplikaty znikaja");
    check(minimalize(SetCollection{ ab, ac, bc }).size() == 3, "rozne zbiory tej samej wielkosci zostaja");

    section("crossUnions");
    const SetCollection X{ MetaboliteSet{"1"}, MetaboliteSet{"2"} };
    const SetCollection Y{ MetaboliteSet{"3"}, MetaboliteSet{"4"} };
    check(asSet(crossUnions(X, Y)) ==
        asSet(SetCollection{ MetaboliteSet{"1", "3"}, MetaboliteSet{"1", "4"},
                            MetaboliteSet{"2", "3"}, MetaboliteSet{"2", "4"} }),
        "{{1},{2}} x {{3},{4}} = 4 sumy");
    check(crossUnions(X, noSolutions).empty(), "X x {} = {}");
    check(crossUnions(noSolutions, X).empty(), "{} x X = {}");
    check(asSet(crossUnions(X, onlyEmpty)) == asSet(X), "X x {pusty} = X");
    check(asSet(crossUnions(onlyEmpty, X)) == asSet(X), "{pusty} x X = X");
    check(asSet(crossUnions(X, X)) == asSet(X), "{{1},{2}} x {{1},{2}} = {{1},{2}} po minimalizacji");
    check(asSet(crossUnions(SetCollection{ MetaboliteSet{"p0"}, MetaboliteSet{"p2", "p3"} },
        SetCollection{ MetaboliteSet{"p4"}, MetaboliteSet{"p0"} })) ==
        asSet(SetCollection{ MetaboliteSet{"p0"}, MetaboliteSet{"p2", "p3", "p4"} }),
        "przyklad z proba.pnt dla celu {p5,p6}: {p0} i {p2,p3,p4}");

    section("buildNetwork");
    check(data.reactions.size() == 13, "plik zawiera 13 tranzycji");
    check(net.reactions.size() == 5, "zostaje 5 reakcji (bez wejsciowych i wyjsciowych)");
    check(idOf(net, "t0") == -1 && idOf(net, "t9") == -1, "t0 (wejsciowa) i t9 (wyjsciowa) odfiltrowane");
    check(net.externalMetabolites == data.sources, "zrodla przepisane z loadera");
    bool sourceIsProduct = false;
    for (MetaboliteSet::const_iterator s = net.externalMetabolites.begin();
        s != net.externalMetabolites.end(); ++s)
        if (net.producers.count(*s)) sourceIsProduct = true;
    check(!sourceIsProduct, "zadne zrodlo nie jest produktem reakcji");

    section("findProducingReactions");
    check(ridsOf(net, findProducingReactions(net, "p5")) == set<string>({ "t6", "t8" }), "p5 <- t6, t8");
    check(ridsOf(net, findProducingReactions(net, "p6")) == set<string>({ "t5", "t6" }), "p6 <- t5, t6");
    check(ridsOf(net, findProducingReactions(net, "p7")) == set<string>({ "t7" }), "p7 <- t7");
    check(ridsOf(net, findProducingReactions(net, "p8")) == set<string>({ "t11" }), "p8 <- t11");
    check(findProducingReactions(net, "p0").empty(), "zrodlo p0 nie ma producentow");
    check(findProducingReactions(net, "nie_istnieje").empty(), "nieznany metabolit -> pusty wektor");
    const vector<int> p5ids = findProducingReactions(net, "p5");
    check(p5ids.size() == 2 && p5ids[0] < p5ids[1], "indeksy rosnaco");

    section("isReactionMinimal");
    const int t5 = idOf(net, "t5"), t6 = idOf(net, "t6"), t7 = idOf(net, "t7"),
        t8 = idOf(net, "t8"), t11 = idOf(net, "t11");
    const MetaboliteSet haveP0{ "p0" }, haveP4{ "p4" }, haveP2P3{ "p2", "p3" }, haveAll{ "p0", "p2", "p3" };

    // p5 <- t6 (brakuje {p0}) lub t8 (brakuje {p2,p3})
    check(isReactionMinimal(net, t6, "p5", empty), "A={}: t6 dla p5 minimalna");
    check(isReactionMinimal(net, t8, "p5", empty), "A={}: t8 dla p5 minimalna (braki nieporownywalne)");
    check(isReactionMinimal(net, t6, "p5", haveP0), "A={p0}: t6 minimalna (zero brakow)");
    check(!isReactionMinimal(net, t8, "p5", haveP0), "A={p0}: t8 odpada");
    check(!isReactionMinimal(net, t6, "p5", haveP2P3), "A={p2,p3}: t6 odpada");
    check(isReactionMinimal(net, t8, "p5", haveP2P3), "A={p2,p3}: t8 minimalna");
    // remis: obie bez brakow, zostaje dokladnie jedna (o mniejszym indeksie)
    check(isReactionMinimal(net, std::min(t6, t8), "p5", haveAll), "remis: wygrywa mniejszy indeks");
    check(!isReactionMinimal(net, std::max(t6, t8), "p5", haveAll), "remis: przegrywa wiekszy indeks");
    // jedyny producent jest zawsze minimalny
    check(isReactionMinimal(net, t7, "p7", empty), "jedyny producent p7");
    check(isReactionMinimal(net, t11, "p8", haveAll), "jedyny producent p8");
    // ta sama reakcja, rozne metabolity: t6 produkuje p5 i p6
    check(isReactionMinimal(net, t6, "p5", haveP4), "A={p4}: t6 dla p5 minimalna");
    check(!isReactionMinimal(net, t6, "p6", haveP4), "A={p4}: t6 dla p6 odpada (t5 ma zero brakow)");
    check(isReactionMinimal(net, t5, "p6", haveP4), "A={p4}: t5 dla p6 minimalna");
    // bledne argumenty
    bool threwInvalid = false;
    try { isReactionMinimal(net, t7, "p5", empty); }
    catch (const invalid_argument&) { threwInvalid = true; }
    check(threwInvalid, "reakcja nie produkuje metabolitu -> invalid_argument");
    bool threwRange = false;
    try { isReactionMinimal(net, 999, "p5", empty); }
    catch (const out_of_range&) { threwRange = true; }
    check(threwRange, "zly indeks reakcji -> out_of_range");
    // niezmiennik: gdy metabolit ma producentow, przynajmniej jeden jest minimalny
    const MetaboliteSet availableSets[] = { empty, haveP0, haveP4, haveP2P3, haveAll };
    const char* targets[] = { "p5", "p6", "p7", "p8" };
    bool alwaysOneLeft = true;
    for (size_t s = 0; s < 5; ++s) {
        for (size_t m = 0; m < 4; ++m) {
            const vector<int> ids = findProducingReactions(net, targets[m]);
            int minimalCount = 0;
            for (size_t k = 0; k < ids.size(); ++k)
                if (isReactionMinimal(net, ids[k], targets[m], availableSets[s])) ++minimalCount;
            if (ids.empty() || minimalCount < 1) alwaysOneLeft = false;
        }
    }
    check(alwaysOneLeft, "zawsze zostaje co najmniej jeden producent");

    endSection();
    cout << (totalFailed == 0 ? "Wszystkie testy przeszly.\n"
        : "Niezaliczonych sprawdzen: " + to_string(totalFailed) + "\n");
    return totalFailed;
}


int main(int argc, char* argv[]) {
    try {
        if (argc > 1 && string(argv[1]) == "--test") {
            if (argc < 3) throw invalid_argument("Uzycie: --test plik.pnt");
            return runTests(argv[2]) == 0 ? 0 : 1;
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

        MetabolicNetworkData siec = load_network(plik);

        cout << "wczytano plik: " << plik << "\n";
        cout << "miejsca:   " << siec.places.size() << "\n";
        cout << "tranzycje:  " << siec.reactions.size() << "\n";
        cout << "zrodla:   " << siec.sources.size() << "\n";

        Network network = buildNetwork(siec);

        if (argc > 2) {
            string cel = MetabolicNetworkData::trim(argv[2]);
            if (siec.places.count(cel)) {
                network.targets.insert(cel);
            }
            else if (siec.name_to_pid.count(cel)) {
                network.targets.insert(siec.name_to_pid.at(cel));
            }
            else {
                throw invalid_argument("Nie znaleziono celu: " + cel);
            }
            cout << "cel:       " << *network.targets.begin() << "\n";
        }

    }
    catch (const exception& e) {
        cerr << "Blad: " << e.what() << "\n";
        return 1;
    }

    return 0;
}