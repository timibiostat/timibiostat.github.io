---
layout: page
title: People
permalink: /people/
members:
  - name: Sabina A. Murphy, MPH
    role: Director
    initials: SM
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

  - name: Kyungah (Kelly) Im, PhD
    role: Associate Director
    initials: KI
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Julia F. Kuder, MA
    role: Director of Statistical Programming
    initials: JK
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Andrea Bellavia, PhD
    role: Director of Statistical Education
    initials: AB
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    link: "https://andreabellavia.github.io/"
    # bio: "Test"

    
  - name: Erica L. Goodrich, MS
    role: Lead Biostatistician
    initials: EG
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Jianping Guo, MS
    role: Lead Biostatistician
    initials: JG
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Jeong-Gun Park, PhD
    role: Lead Biostatistician
    initials: JP
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Frederick Kamanu, PhD
    role: Computational Biologist
    initials: FK
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Yi-Pin Lai, PhD
    role: Computational Biologist
    initials: YL
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    link: "https://github.com/yi-pin-lai"
    # bio: "Add a short bio here."

    
  - name: Giorgio EM Melloni, PhD
    role: Computational Biologist
    initials: GM
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Michael G. Palazzolo, MS
    role: Biostatistician
    initials: MP
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Xinhui Ran, MS
    role: Biostatistician
    initials: XR
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."

    
  - name: Shuanglu Zhang, MPH
    role: Biostatistician/Programmer
    initials: SZ
    # photo: "https://timibiostat.github.io/docs/people/sabina-murphy.jpg"
    # link: "https://example.org/profile"
    # bio: "Add a short bio here."
---

<style>
.timi-people-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(min(100%, 200px), 1fr));
  gap: 1rem;
  margin-bottom: 2rem;
}

.timi-person {
  padding: 1.25rem;
  text-align: center;
  border: 1px solid #d8dfe7;
  border-radius: 0.5rem;
}

.timi-person .timi-portrait {
  display: grid;
  place-items: center;
  width: 112px;
  height: 112px;
  margin: 0 auto 1rem;
  border-radius: 50%;
  object-fit: cover;
  background: #e9eef4;
  color: #29425f;
  font-size: 1.5rem;
  font-weight: 600;
}

.timi-person h3 {
  margin: 0 0 0.35rem;
  font-size: 1.05rem;
  line-height: 1.3;
}

.timi-person p {
  margin: 0.35rem 0 0;
}

.timi-person .timi-bio {
  margin-top: 0.75rem;
  text-align: left;
}

.timi-team-photos {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(min(100%, 260px), 1fr));
  gap: 1rem;
  align-items: start;
  margin-bottom: 2rem;
}

.timi-team-photos img {
  display: block;
  width: 100%;
  height: auto;
  border-radius: 0.5rem;
}
</style>

## Current Members

<div class="timi-people-grid">
{% for member in page.members %}
  <article class="timi-person">
    {% if member.photo and member.photo != "" %}
    <img class="timi-portrait" src="{{ member.photo | escape }}" alt="" width="112" height="112" loading="lazy">
    {% else %}
    <div class="timi-portrait" aria-hidden="true">{{ member.initials | escape }}</div>
    {% endif %}
    <h3>{{ member.name | escape }}</h3>
    <p>{{ member.role | escape }}</p>
    {% if member.bio and member.bio != "" %}
    <p class="timi-bio">{{ member.bio | escape }}</p>
    {% endif %}
    {% if member.link and member.link != "" %}
    <p><a href="{{ member.link | escape }}" aria-label="View profile for {{ member.name | escape }}">View profile</a></p>
    {% endif %}
  </article>
{% endfor %}
</div>

## Team Photos

<div class="timi-team-photos">
  <img src="https://timibiostat.github.io/docs/dinner.jpg" alt="TIMI Biostatistics team at dinner" loading="lazy">
</div>

## Former Members

- Aurora Gaeta, PhD — Intern
- Robert Thiesmeier, PhD — Intern
- Minao Tang, MS — Lead Biostatistician
- Yared Gurmu, PhD — Lead Biostatistician
- Francesco Nordio, PhD — Lead Biostatistician
- Estella Kanevsky, MS — Lead Biostatistician
- Rose Hamershock, MS — Lead Biostatistician
- Ottavio Bianchi, MS — Intern
- Naveen Deenadayalu, MS — Programming Manager
- Marco Trevisan, MS — Intern
- Ping He, MS — Lead Biostatistician
- Jing Zhou, MS — Lead Biostatistician

